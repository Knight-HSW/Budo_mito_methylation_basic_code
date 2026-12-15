#!/bin/bash
# ====================================================================
# 第 3w 步：重测序（WGS）线粒体分析 —— 每个样本比对到自己的组装线粒体
#
#   与 step_wgs_mito.sh 的判定方法相同（wgs_mito_variants.py 不变），参考只用样本自己的组装：
#     每个样本 → 自己的组装序列（refs_manifest.tsv 中的 seqid）
#         C 用第 3b 步的 <样本>/comb（核基因组 + 本样本线粒体，需 BWA=1 建过 bwa 索引）
#   目的：
#     1. 组装质量：自身 reads 对自身组装应几乎没有纯质变异；出现的纯质变异 / 插入缺失就是组装错误
#     2. 异质性位点（样本坐标）→ wgbs_mask.bed → 第 3d 步的 variant 标记
#     3. 不经亚硫酸氢盐处理时的 NUMT 影响（A vs C 窗口保留率）
#   旋转参考：把本样本序列从中点（第 floor(L/2)+1 位）处切开重接，使原序列首尾连接处
#   位于旋转参考中部，用来补足 D-loop 两端的覆盖。
#   全部 clean reads 先比对到本样本线粒体，取比对上的 read 对作为候选 reads（约 1–3 小时 / 样本）。
#
# 运行：
#   conda activate bismark
#   cd ${WORK_ROOT}/PBS        # wgs_mito_variants.py 放在同一目录
#   nohup bash step3w_wgs_own_mito.sh > step3w.nohup.out 2>&1 &
# 结果：${OUTROOT}/wgs_mito_summary.tsv、variant_matrix.tsv、wgbs_mask.bed、numt_low_retention_windows.bed
#       variant_matrix.tsv 用第 3a 步 5 条组装的比对列号（aln_pos1）合并各样本的位点
#       （wgbs_mask.bed 与 numt_low_retention_windows.bed 第 1 列是各样本自己的 seqid，坐标为样本坐标）
# 中断后重新运行会跳过已完成的步骤。
# ====================================================================

# ---------------------------------------------------------------------------
# 根目录：用环境变量覆盖，不必改脚本本体
#   WORK_ROOT    结果与 reads 根目录（服务器 17T 盘上的位置）
#   GENOME_ROOT  参考基因组根目录（服务器 20T 盘上的位置）
# ---------------------------------------------------------------------------
WORK_ROOT="${WORK_ROOT:-$HOME/takin_work}"
GENOME_ROOT="${GENOME_ROOT:-$HOME/takin_genome}"


# ---------------------- 1. 配置（只改这里） --------------------------
CONDA_ENV="bismark"   # 需要 bwa、samtools (≥1.10)、bcftools (≥1.10)、bgzip/tabix、python3
WGSROOT="${WORK_ROOT}/WGS_Data"         # <样本>_1.clean.fq.gz 或 <样本>/<样本>_1.clean.fq.gz
PREP_DIR="${GENOME_ROOT}/Takin_own_mito_refs/prep"          # 第 3a 步输出
REFROOT="${GENOME_ROOT}/Takin_own_mito_refs"                # 第 3b 步索引
OUTROOT="${WORK_ROOT}/WGS_mito_own_v3"   # 新目录
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PY="${SCRIPT_DIR}/wgs_mito_variants.py"

SAMPLES="DZD02 DZD_P HWQ_5 XZ_LN YX_LN"
THREADS=48            # bwa 线程数
PLATFORM="DNBSEQ"     # BGI 测序平台

# ---------------------- 2. 环境与检查 --------------------------------
if [ "${CONDA_DEFAULT_ENV:-}" != "$CONDA_ENV" ]; then
    CONDA_BASE="$(conda info --base 2>/dev/null)"
    [ -f "$CONDA_BASE/etc/profile.d/conda.sh" ] || { echo "找不到 conda"; exit 1; }
    source "$CONDA_BASE/etc/profile.d/conda.sh"
    conda activate "$CONDA_ENV" || { echo "无法激活 $CONDA_ENV"; exit 1; }
fi
set -uo pipefail
die() { echo "[$(date)] 错误: $*"; exit 1; }
for t in bwa samtools bcftools bgzip tabix python3; do
    command -v "$t" >/dev/null 2>&1 || die "环境 $CONDA_ENV 中找不到 $t"
done
[ -s "$PY" ] || die "找不到 $PY（应与本脚本放在同一目录）"
MAN="${PREP_DIR}/refs_manifest.tsv"
[ -s "$MAN" ] || die "找不到 $MAN（先运行第 3a 步）"
man_get() { awk -F'\t' -v s="$1" -v k="$2" 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; next} $1==s{print $c[k]; exit}' "$MAN"; }
mkdir -p "$OUTROOT/ref" || die "无法创建 $OUTROOT"
LOG="${OUTROOT}/step3w.log"
exec > >(tee -a "$LOG") 2>&1

NCPU=$(nproc); [ "$THREADS" -gt "$NCPU" ] && THREADS=$NCPU
ST=$(( THREADS / 4 )); [ "$ST" -lt 2 ] && ST=2
echo "[$(date)] 开始。核数 $NCPU，bwa 线程 $THREADS"
echo "bwa: $(bwa 2>&1 | grep -m1 Version)"; samtools --version | head -n1; bcftools --version | head -n1
[ -s "${REFROOT}/nuclear_seq_lengths.tsv" ] || die "缺少 ${REFROOT}/nuclear_seq_lengths.tsv（第 3b 步生成）"
GSIZE=$(awk -F'\t' '{s+=$2} END{printf "%d", s}' "${REFROOT}/nuclear_seq_lengths.tsv")

# 先检查全部样本的参考，避免跑到一半才发现缺索引
for S in $SAMPLES; do
    CHR=$(man_get "$S" seqid); [ -n "$CHR" ] || die "refs_manifest.tsv 中没有 $S"
    CF="${REFROOT}/${S}/comb/Takin_chr_genome_plus_${S}_mito.fa"
    [ -f "${REFROOT}/${S}/comb/index.done" ] && [ -s "$CF" ] || die "$S 的合并参考未建好: $CF（先运行第 3b 步）"
    [ -s "${CF}.bwt" ] || die "$CF 没有 bwa 索引：把第 3b 步的 BWA 改为 1 后重新运行第 3b 步（已建好的 Bismark 索引会跳过）"
    n=$(grep -c "^>${CHR}\([[:space:]]\|$\)" "$CF"); [ "$n" -eq 1 ] || die "$CF 中 $CHR 出现 $n 次"
    [ -s "$(man_get "$S" alnmap)" ] || die "缺少 $S 的 alnmap（refs_manifest.tsv 需为新版第 3a 步输出）"
done
echo "核基因组总长: $GSIZE bp"

# ---------------------- 4. 工具函数 ----------------------------------
# bwa 输出 → 补 mate 信息 → 坐标排序 → 标记重复 → 建索引
to_bam() {   # $1 = 输出 BAM；标准输入为 bwa 的 SAM
    samtools fixmate -m -u -@ "$ST" - - \
      | samtools sort -u -@ "$ST" -m 2G -T "${1%.bam}.tmp" - \
      | samtools markdup -@ "$ST" -s - "$1" 2> "${1%.bam}.markdup.log" \
      && samtools index -@ "$ST" "$1"
}
allele_counts() {   # $1 = BAM, $2 = 参考, $3 = 序列名, $4 = 输出
    bcftools mpileup -f "$2" -r "$3" -d 10000000 -L 10000000 -q 20 -Q 20 -a FORMAT/AD,FORMAT/ADF,FORMAT/ADR \
        --threads "$ST" "$1" 2> "${4}.log" \
      | bcftools query -f '%POS\t%REF\t%ALT\t[%AD]\t[%ADF]\t[%ADR]\n' > "$4"
}
n_read1() { samtools view -c -@ "$ST" -f 64 "$@"; }

# 每个样本的线粒体参考与旋转参考（序列名 = 组装 seqid / seqid_rot）
make_ref() {   # $1 = 样本 → 设置 REF ROT CHR MITO_LEN SHIFT_S COMB_FA
    local S=$1 D
    CHR=$(man_get "$S" seqid)
    D="${OUTROOT}/ref/${S}"; mkdir -p "$D"
    REF="${D}/${S}_mito.fa"; ROT="${D}/${S}_mito_rot.fa"
    COMB_FA="${REFROOT}/${S}/comb/Takin_chr_genome_plus_${S}_mito.fa"
    if [ ! -s "${REF}.bwt" ] || [ ! -s "${ROT}.bwt" ] || [ ! -s "${D}/shift.txt" ]; then
        python3 - "$(man_get "$S" fasta)" "$REF" "$ROT" "$CHR" "$(man_get "$S" md5)" > "${D}/shift.txt" <<'EOF' || return 1
import sys, hashlib
src, ref, rot, name, md5 = sys.argv[1:6]
lines = [l.strip() for l in open(src) if l.strip()]
assert lines[0][1:].split()[0] == name, "fasta 序列名与 manifest 不符"
s = "".join(l for l in lines[1:] if not l.startswith(">")).upper()
assert hashlib.md5(s.encode()).hexdigest() == md5, "fasta md5 与 manifest 不符"
k = len(s) // 2
r = s[k:] + s[:k]
assert r[len(s) - k:] + r[:len(s) - k] == s
w = lambda p, n, q: open(p, "w").write(">" + n + "\n" + "\n".join(q[i:i + 80] for i in range(0, len(q), 80)) + "\n")
w(ref, name, s); w(rot, name + "_rot", r)
print(k)
EOF
        for f in "$REF" "$ROT"; do
            bwa index "$f" > "${f}.index.log" 2>&1 || return 1
            samtools faidx "$f" || return 1
        done
    fi
    SHIFT_S=$(cat "${D}/shift.txt")
    MITO_LEN=$(awk 'NR==1{print $2}' "${REF}.fai")
    [ "$MITO_LEN" = "$(man_get "$S" length)" ] || { echo "$REF 长度与 manifest 不符"; return 1; }
    [ -s "${COMB_FA}.fai" ] || samtools faidx "$COMB_FA" || return 1
}

# ---------------------- 5. 逐个样本 ----------------------------------
SUMMARY="${OUTROOT}/wgs_mito_summary.tsv"; : > "${SUMMARY}.tmp"
FAILED=""
for S in $SAMPLES; do
    echo; echo "[$(date)] ===== $S ====="
    make_ref "$S" || { echo "$S 参考准备失败"; FAILED="$FAILED $S"; continue; }
    echo "  参考 $CHR（$MITO_LEN bp），旋转参考起点 第 $((SHIFT_S + 1)) 位"
    W="${OUTROOT}/${S}"; mkdir -p "$W"; cd "$W" || continue
    RG="@RG\tID:${S}_WGS\tSM:${S}\tLB:${S}_WGS\tPL:${PLATFORM}"

    # 5.1 候选 reads：全部 clean reads 先比对到本样本线粒体，取有比对的 read 对
    NEED=0; for d in A Arot C; do [ -f "${d}.done" ] || NEED=1; done
    if [ "$NEED" -eq 1 ] && { [ ! -s "${S}_cand_2.fq.gz" ] || [ ! -f cand.done ]; }; then
        rm -f "${S}_cand_1.fq.gz" "${S}_cand_2.fq.gz"
        R1="${WGSROOT}/${S}_1.clean.fq.gz"; R2="${WGSROOT}/${S}_2.clean.fq.gz"
        [ -s "$R1" ] || { R1="${WGSROOT}/${S}/${S}_1.clean.fq.gz"; R2="${WGSROOT}/${S}/${S}_2.clean.fq.gz"; }
        [ -s "$R1" ] && [ -s "$R2" ] || { echo "找不到 ${S} 的 fastq"; FAILED="$FAILED $S"; continue; }
        echo "[$(date)] 全部 reads 比对到本样本线粒体（约 1–3 小时）"
        bwa mem -t "$THREADS" -R "$RG" "$REF" "$R1" "$R2" 2> "${S}_full.bwa.log" \
          | samtools view -u -G 12 - \
          | samtools sort -n -u -@ "$ST" -m 2G -T "${S}.full.tmp" -o "${S}_full.bam" - \
          || { echo "全量比对失败"; FAILED="$FAILED $S"; continue; }
        awk '/\[M::process\] read [0-9]+ sequences/{for(i=1;i<=NF;i++) if($i=="read") s+=$(i+1)} END{printf "%d\n", s/2}' \
            "${S}_full.bwa.log" > total_pairs.txt
        SRC="${S}_full.bam"
        [ "$(cat total_pairs.txt)" -gt 0 ] 2>/dev/null || { echo "读不出总 read 对数"; FAILED="$FAILED $S"; continue; }
        samtools collate -u -O -@ "$ST" "$SRC" "${S}.collate.tmp" \
          | samtools fastq -@ "$ST" -n -1 "${S}_cand_1.fq.gz" -2 "${S}_cand_2.fq.gz" -0 /dev/null -s /dev/null - \
          2> "${S}_cand.log" || { echo "导出候选 reads 失败"; FAILED="$FAILED $S"; continue; }
        rm -f "${S}_full.bam"
        touch cand.done
    fi
    TOT=$(cat total_pairs.txt)

    # 5.2 A、Arot、C（输入都是候选 reads，各自标记重复）
    if [ ! -f A.done ]; then
        bwa mem -t "$THREADS" -R "$RG" "$REF" "${S}_cand_1.fq.gz" "${S}_cand_2.fq.gz" 2> "${S}_A.bwa.log" \
          | samtools view -u -G 12 - | to_bam "${S}_A.bam" && touch A.done || { echo "A 比对失败"; FAILED="$FAILED $S"; continue; }
    fi
    if [ ! -f Arot.done ]; then
        bwa mem -t "$THREADS" -R "$RG" "$ROT" "${S}_cand_1.fq.gz" "${S}_cand_2.fq.gz" 2> "${S}_Arot.bwa.log" \
          | to_bam "${S}_Arot.bam" && touch Arot.done || { echo "Arot 比对失败"; FAILED="$FAILED $S"; continue; }
    fi
    if [ ! -f C.done ]; then
        echo "[$(date)] C: 候选 reads 比对到核基因组 + 本样本线粒体"
        bwa mem -t "$THREADS" -R "$RG" "$COMB_FA" "${S}_cand_1.fq.gz" "${S}_cand_2.fq.gz" 2> "${S}_C.bwa.log" \
          | to_bam "${S}_C.bam" && touch C.done || { echo "C 比对失败"; FAILED="$FAILED $S"; continue; }
    fi

    # 5.3 计数（read1、非次要、非补充；非重复且 MAPQ≥20 的为可用 reads）
    A_ALL=$(n_read1 -F 0x904 "${S}_A.bam" "$CHR")
    A_OK=$(n_read1 -F 0xD04 -q 20 "${S}_A.bam" "$CHR")
    C_MT_ALL=$(n_read1 -F 0xD04 "${S}_C.bam" "$CHR")
    C_OK=$(n_read1 -F 0xD04 -q 20 "${S}_C.bam" "$CHR")
    C_ALL_Q=$(n_read1 -F 0xD04 -q 20 "${S}_C.bam")
    C_AMB=$(( C_MT_ALL - C_OK )); C_NUC=$(( C_ALL_Q - C_OK ))

    # 5.4 等位基因计数与深度
    [ -s "${S}_A.counts.tsv" ]    || allele_counts "${S}_A.bam"    "$REF"     "$CHR"       "${S}_A.counts.tsv"
    [ -s "${S}_C.counts.tsv" ]    || allele_counts "${S}_C.bam"    "$COMB_FA" "$CHR"       "${S}_C.counts.tsv"
    [ -s "${S}_Arot.counts.tsv" ] || allele_counts "${S}_Arot.bam" "$ROT"     "${CHR}_rot" "${S}_Arot.counts.tsv"
    for f in "${S}_A.counts.tsv" "${S}_C.counts.tsv" "${S}_Arot.counts.tsv"; do
        [ -s "$f" ] || { echo "$f 为空，见 ${f}.log"; FAILED="$FAILED $S"; continue 2; }
    done
    samtools depth -a -r "$CHR" -q 20 -Q 20 "${S}_A.bam" > dA.tmp
    samtools depth -a -r "$CHR" -q 20 -Q 20 "${S}_C.bam" > dC.tmp
    paste dA.tmp <(cut -f3 dC.tmp) > "${S}_depth.tsv"; rm -f dA.tmp dC.tmp
    [ "$(wc -l < "${S}_depth.tsv")" -eq "$MITO_LEN" ] || { echo "深度文件行数不等于线粒体长度"; FAILED="$FAILED $S"; continue; }

    # 5.5 变异判定与汇总（坐标 = 本样本组装坐标）
    python3 "$PY" --sample "$S" --a "${S}_A.counts.tsv" --c "${S}_C.counts.tsv" --arot "${S}_Arot.counts.tsv" \
        --depth "${S}_depth.tsv" --chrom "$CHR" --length "$MITO_LEN" --shift "$SHIFT_S" --ref-fasta "$REF" \
        --total-pairs "$TOT" --a-all "$A_ALL" --a-pairs "$A_OK" --c-pairs "$C_OK" --c-ambig "$C_AMB" \
        --c-nuclear "$C_NUC" --genome-size "$GSIZE" --out-prefix "$S" \
        || { echo "变异判定失败"; FAILED="$FAILED $S"; continue; }

    # 5.6 一致序列（与组装相同说明组装无误；不同处即组装需修正的位置）
    bgzip -f "${S}_consensus.vcf" && tabix -f -p vcf "${S}_consensus.vcf.gz" \
      && bcftools consensus -f "$REF" "${S}_consensus.vcf.gz" 2> "${S}_consensus.log" \
         | sed "1s/.*/>${S}_wgs_polished/" > "${S}_wgs_polished.fa" \
      || { echo "一致序列失败"; FAILED="$FAILED $S"; continue; }
    NV=$(zcat "${S}_consensus.vcf.gz" | grep -vc '^#')
    echo "  WGS 主等位与组装不同的位置: $NV 个（应为 0 或极少；>0 时见 ${W}/${S}_sites.tsv 中 major_variant）"

    if [ -s "${SUMMARY}.tmp" ]; then tail -n +2 "${S}_summary.tsv" >> "${SUMMARY}.tmp"; else cat "${S}_summary.tsv" > "${SUMMARY}.tmp"; fi
    rm -f "${S}_cand_1.fq.gz" "${S}_cand_2.fq.gz" cand.done   # A.bam 保留，可重新导出
done
mv "${SUMMARY}.tmp" "$SUMMARY"

# ---------------------- 6. 跨样本汇总 --------------------------------
cd "$OUTROOT" || die "无法进入 $OUTROOT"
# 6.1 变异矩阵：各样本坐标经 alnmap 换成 5 条组装的比对列号后合并
python3 - "$MAN" $SAMPLES <<'EOF'
import sys, os
man_path, samples = sys.argv[1], sys.argv[2:]
man = {}
with open(man_path) as fh:
    hdr = fh.readline().rstrip("\n").split("\t")
    for l in fh:
        f = l.rstrip("\n").split("\t"); man[f[0]] = dict(zip(hdr, f))
rows = {}
for s in samples:
    f = os.path.join(s, s + "_sites.tsv")
    if not os.path.exists(f) or s not in man:
        continue
    am = {}
    with open(man[s]["alnmap"]) as fh:
        fh.readline()
        for l in fh:
            x = l.rstrip("\n").split("\t"); am[int(x[0])] = int(x[2])
    hdr = None
    for line in open(f):
        x = line.rstrip("\n").split("\t")
        if hdr is None:
            hdr = x; continue
        d = dict(zip(hdr, x))
        alt = d["major"] if "major_variant" in d["cls"] else d["minor"]
        af = d["major_af"] if "major_variant" in d["cls"] else d["minor_af"]
        p = int(d["pos"])
        key = (am[p], d["type"], d["ref"], alt)
        cell = "%s@%d:%s:%.3f" % (s, p, d["cls"], float(af)) + (":" + d["flags"] if d["flags"] != "." else "")
        rows.setdefault(key, {})[s] = cell
with open("variant_matrix.tsv", "w") as w:
    w.write("aln_pos1\ttype\tref\talt\t" + "\t".join(samples) + "\n")
    for k in sorted(rows):
        w.write("\t".join([str(k[0]), k[1], k[2], k[3]]) + "\t" + "\t".join(rows[k].get(s, ".") for s in samples) + "\n")
print("variant_matrix.tsv:", len(rows), "个位点（aln_pos1 = 5 条组装的比对列号，见第 3a 步 own_mito_msa.fa；单元格内 样本@样本坐标:类别:频率）")
EOF

# 6.2 WGBS 屏蔽表（第 3d 步读取）：每个样本自己的变异 / 异质性位点及前后 2 bp，样本坐标
for S in $SAMPLES; do
    CHR=$(man_get "$S" seqid); L=$(man_get "$S" length)
    [ -s "${S}/${S}_sites.tsv" ] || continue
    awk -F'\t' -v c="$CHR" -v L="$L" 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} {
        p = $h["pos"]; r = $h["ref"]; a = ($h["cls"] ~ /major_variant/) ? $h["major"] : $h["minor"]
        s = p - 3; e = p + 2 + (length(r) > 1 ? length(r) - 1 : 0)
        if (s < 0) s = 0; if (e > L) e = L
        print c"\t"s"\t"e"\t"$h["cls"]":"r">"a }' "${S}/${S}_sites.tsv"
done | sort -k1,1 -k2,2n -k3,3n > wgbs_mask.bed
# 6.3 不经亚硫酸氢盐处理时合并参考保留率 < 0.9 的 100 bp 窗口（样本坐标）
for S in $SAMPLES; do
    CHR=$(man_get "$S" seqid)
    [ -s "${S}/${S}_windows.tsv" ] && awk -F'\t' -v c="$CHR" -v s="$S" 'NR>1 && $6==0 && $5!="nan" && $5<0.9 {print c"\t"$1-1"\t"$2"\t"s":"$5}' "${S}/${S}_windows.tsv"
done | sort -k1,1 -k2,2n > numt_low_retention_windows.bed

echo
echo "[$(date)] 完成。"
[ -n "$FAILED" ] && echo "未完成样本:$FAILED（见 $LOG 和各样本目录下的 *.log）"
echo "请发回: $SUMMARY"
echo "        ${OUTROOT}/variant_matrix.tsv"
echo "        ${OUTROOT}/wgbs_mask.bed"
echo "        ${OUTROOT}/numt_low_retention_windows.bed"
