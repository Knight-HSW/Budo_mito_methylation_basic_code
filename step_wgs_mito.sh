#!/bin/bash
# ====================================================================
# 重测序（WGS）数据的线粒体分析：为 WGBS 线粒体甲基化分析提供
#   1. 每个样本线粒体的纯质变异、异质性位点 → WGBS 位点屏蔽表
#   2. 每个样本的线粒体一致序列 → WGBS 重新比对用的个体参考
#   3. 不经亚硫酸氢盐处理时的 NUMT 影响（仅线粒体 vs 核基因组+线粒体）→ 与 WGBS 预实验的 C_retained_pct 对照
#
# 流程（每个样本）：
#   A    全部 clean reads → 仅线粒体参考（bwa mem），保留至少一条 mate 比对上的 read 对，标记重复
#   Arot A 中的 read 对 → 旋转线粒体参考（起点移到第 SHIFT+1 位），用于线性参考两端 300 bp 的变异判定
#   C    A 中的 read 对 → 核基因组 + 线粒体合并参考（与 WGBS 用同一个 fasta）
#   bcftools mpileup 逐位点统计各等位基因的正/反链 reads 数，wgs_mito_variants.py 判定变异并汇总
#
# 运行：
#   cd ${WORK_ROOT}/PBS        # wgs_mito_variants.py 放在同一目录
#   nohup bash step_wgs_mito.sh > step_wgs_mito.nohup.out 2>&1 &
# 结果：${OUTROOT}/wgs_mito_summary.tsv、variant_matrix.tsv、wgbs_mask.bed、numt_low_retention_windows.bed、
#       各样本目录下的 <样本>_sites.tsv 和 <样本>_mito_consensus.fa —— 请把前四个文件发给我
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
WGSROOT="${WORK_ROOT}/WGS_Data"     # <样本>_1.clean.fq.gz / <样本>_2.clean.fq.gz
MITO_FA="${GENOME_ROOT}/Takin_Hu_genomic_Methylation/Takin_Mito_Methylation_dict/Budorcas_taxicolor_whitei.fasta"
COMB_DIR="${GENOME_ROOT}/Takin_Genome_Mito_Methylation_dict"   # 第 1 步已建好的合并参考
COMB_FA="${COMB_DIR}/Takin_chr_genome_plus_mito.fa"
OUTROOT="${WORK_ROOT}/WGS_mito"
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
PY="${SCRIPT_DIR}/wgs_mito_variants.py"

SAMPLES="DZD02 DZD_P HWQ_5 XZ_LN YX_LN"
THREADS=48            # bwa 线程数
SHIFT=8290            # 旋转参考的起点（原第 8291 位，位于 ATP6 内）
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
    command -v "$t" >/dev/null 2>&1 || die "环境 $CONDA_ENV 中找不到 $t。可以单独建一个环境：
    conda create -n wgs_mito -c conda-forge -c bioconda bwa samtools bcftools htslib python=3.10
  然后把脚本第 1 节的 CONDA_ENV 改成 wgs_mito"
done
[ -s "$PY" ] || die "找不到 $PY（应与本脚本放在同一目录）"
mkdir -p "$OUTROOT/ref" || die "无法创建 $OUTROOT"
LOG="${OUTROOT}/step_wgs_mito.log"
exec > >(tee -a "$LOG") 2>&1

NCPU=$(nproc); [ "$THREADS" -gt "$NCPU" ] && THREADS=$NCPU
ST=$(( THREADS / 4 )); [ "$ST" -lt 2 ] && ST=2      # samtools 线程
echo "[$(date)] 开始。核数 $NCPU，bwa 线程 $THREADS"
echo "bwa: $(bwa 2>&1 | grep -m1 Version)"; samtools --version | head -n1; bcftools --version | head -n1

[ -s "$MITO_FA" ] || die "找不到线粒体参考 $MITO_FA"
[ -f "${COMB_DIR}/index.done" ] && [ -s "$COMB_FA" ] || die "合并参考未建好: $COMB_FA（先运行第 1 步）"
[ -s "${COMB_DIR}/nuclear_seq_lengths.tsv" ] || die "缺少 ${COMB_DIR}/nuclear_seq_lengths.tsv"
GSIZE=$(awk -F'\t' '{s+=$2} END{printf "%d", s}' "${COMB_DIR}/nuclear_seq_lengths.tsv")
MITO_CHR=$(grep -m1 '>' "$MITO_FA" | sed 's/^>//; s/[[:space:]].*//')
grep -q "^>${MITO_CHR}\([[:space:]]\|$\)" "$COMB_FA" || die "合并参考中找不到 $MITO_CHR"
echo "线粒体: $MITO_CHR   核基因组总长: $GSIZE bp"

# ---------------------- 3. 参考与索引 --------------------------------
REF="${OUTROOT}/ref/mito.fa"; ROT="${OUTROOT}/ref/mito_rot.fa"
if [ ! -s "${REF}.bwt" ] || [ ! -s "${ROT}.bwt" ]; then
    python3 - "$MITO_FA" "$REF" "$ROT" "$MITO_CHR" "$SHIFT" <<'EOF' || die "写线粒体参考失败"
import sys
src, ref, rot, name, k = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5])
s = "".join(l.strip() for l in open(src) if not l.startswith(">")).upper()
r = s[k:] + s[:k]
assert r[len(s) - k:] + r[:len(s) - k] == s
w = lambda p, n, q: open(p, "w").write(">" + n + "\n" + "\n".join(q[i:i + 80] for i in range(0, len(q), 80)) + "\n")
w(ref, name, s); w(rot, name + "_rot", r)
print(len(s))
EOF
    for f in "$REF" "$ROT"; do bwa index "$f" > "${f}.index.log" 2>&1 || die "bwa index $f 失败"; samtools faidx "$f"; done
fi
MITO_LEN=$(awk 'NR==1{print $2}' "${REF}.fai")
if [ ! -s "${COMB_FA}.bwt" ]; then
    echo "[$(date)] 为合并参考建 bwa 索引（约 1–2 小时，约 5 GB；与 Bismark 索引放在同一目录，互不影响）"
    bwa index "$COMB_FA" > "${COMB_DIR}/bwa_index.log" 2>&1 || die "bwa index 合并参考失败，见 ${COMB_DIR}/bwa_index.log"
fi
[ -s "${COMB_FA}.fai" ] || samtools faidx "$COMB_FA" || die "samtools faidx 合并参考失败"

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

# ---------------------- 5. 逐个样本 ----------------------------------
SUMMARY="${OUTROOT}/wgs_mito_summary.tsv"; : > "${SUMMARY}.tmp"
FAILED=""
for S in $SAMPLES; do
    echo; echo "[$(date)] ===== $S ====="
    W="${OUTROOT}/${S}"; mkdir -p "$W"; cd "$W" || continue
    R1="${WGSROOT}/${S}_1.clean.fq.gz"; R2="${WGSROOT}/${S}_2.clean.fq.gz"
    [ -s "$R1" ] || { R1="${WGSROOT}/${S}/${S}_1.clean.fq.gz"; R2="${WGSROOT}/${S}/${S}_2.clean.fq.gz"; }
    [ -s "$R1" ] && [ -s "$R2" ] || { echo "找不到 ${S} 的 fastq"; FAILED="$FAILED $S"; continue; }
    RG="@RG\tID:${S}_WGS\tSM:${S}\tLB:${S}_WGS\tPL:${PLATFORM}"

    # 5.1 A：全部 reads → 仅线粒体（每个样本约 1–3 小时，主要耗在解压和读 fastq）
    if [ ! -f A.done ]; then
        echo "[$(date)] A: 全部 reads 比对到线粒体"
        bwa mem -t "$THREADS" -R "$RG" "$REF" "$R1" "$R2" 2> "${S}_A.bwa.log" \
          | samtools view -u -G 12 - \
          | to_bam "${S}_A.bam" || { echo "A 比对失败"; FAILED="$FAILED $S"; continue; }
        # bwa 日志中逐批记录读入的 reads 数，求和得到总 read 数
        TOT=$(awk '/\[M::process\] read [0-9]+ sequences/{for(i=1;i<=NF;i++) if($i=="read") s+=$(i+1)} END{printf "%d", s/2}' "${S}_A.bwa.log")
        [ "$TOT" -gt 0 ] || { echo "无法从 bwa 日志读出 reads 数"; FAILED="$FAILED $S"; continue; }
        echo "$TOT" > A.done
    fi
    TOT=$(cat A.done)

    # 5.2 A 中的 read 对导出为 fastq（含重复，以便 Arot 和 C 各自标记重复）
    if [ ! -s "${S}_cand_2.fq.gz" ]; then
        samtools collate -u -O -@ "$ST" "${S}_A.bam" "${S}.collate.tmp" \
          | samtools fastq -@ "$ST" -n -1 "${S}_cand_1.fq.gz" -2 "${S}_cand_2.fq.gz" -0 /dev/null -s /dev/null - \
          2> "${S}_cand.log" || { echo "导出候选 reads 失败"; FAILED="$FAILED $S"; continue; }
    fi

    # 5.3 Arot 与 C
    if [ ! -f Arot.done ]; then
        bwa mem -t "$THREADS" -R "$RG" "$ROT" "${S}_cand_1.fq.gz" "${S}_cand_2.fq.gz" 2> "${S}_Arot.bwa.log" \
          | to_bam "${S}_Arot.bam" && touch Arot.done || { echo "Arot 比对失败"; FAILED="$FAILED $S"; continue; }
    fi
    if [ ! -f C.done ]; then
        echo "[$(date)] C: 候选 reads 比对到核基因组 + 线粒体"
        bwa mem -t "$THREADS" -R "$RG" "$COMB_FA" "${S}_cand_1.fq.gz" "${S}_cand_2.fq.gz" 2> "${S}_C.bwa.log" \
          | to_bam "${S}_C.bam" && touch C.done || { echo "C 比对失败"; FAILED="$FAILED $S"; continue; }
    fi

    # 5.4 计数（read1、非次要、非补充；非重复且 MAPQ≥20 的为可用 reads）
    A_ALL=$(n_read1 -F 0x904 "${S}_A.bam" "$MITO_CHR")
    A_OK=$(n_read1 -F 0xD04 -q 20 "${S}_A.bam" "$MITO_CHR")
    C_MT_ALL=$(n_read1 -F 0xD04 "${S}_C.bam" "$MITO_CHR")
    C_OK=$(n_read1 -F 0xD04 -q 20 "${S}_C.bam" "$MITO_CHR")
    C_ALL_Q=$(n_read1 -F 0xD04 -q 20 "${S}_C.bam")
    C_AMB=$(( C_MT_ALL - C_OK )); C_NUC=$(( C_ALL_Q - C_OK ))

    # 5.5 等位基因计数与深度
    [ -s "${S}_A.counts.tsv" ]    || allele_counts "${S}_A.bam"    "$REF"     "$MITO_CHR"       "${S}_A.counts.tsv"
    [ -s "${S}_C.counts.tsv" ]    || allele_counts "${S}_C.bam"    "$COMB_FA" "$MITO_CHR"       "${S}_C.counts.tsv"
    [ -s "${S}_Arot.counts.tsv" ] || allele_counts "${S}_Arot.bam" "$ROT"     "${MITO_CHR}_rot" "${S}_Arot.counts.tsv"
    for f in "${S}_A.counts.tsv" "${S}_C.counts.tsv" "${S}_Arot.counts.tsv"; do
        [ -s "$f" ] || { echo "$f 为空，见 ${f}.log"; FAILED="$FAILED $S"; continue 2; }
    done
    samtools depth -a -r "$MITO_CHR" -q 20 -Q 20 "${S}_A.bam" > dA.tmp
    samtools depth -a -r "$MITO_CHR" -q 20 -Q 20 "${S}_C.bam" > dC.tmp
    paste dA.tmp <(cut -f3 dC.tmp) > "${S}_depth.tsv"; rm -f dA.tmp dC.tmp
    [ "$(wc -l < "${S}_depth.tsv")" -eq "$MITO_LEN" ] || { echo "深度文件行数不等于线粒体长度"; FAILED="$FAILED $S"; continue; }

    # 5.6 变异判定与汇总
    python3 "$PY" --sample "$S" --a "${S}_A.counts.tsv" --c "${S}_C.counts.tsv" --arot "${S}_Arot.counts.tsv" \
        --depth "${S}_depth.tsv" --chrom "$MITO_CHR" --length "$MITO_LEN" --shift "$SHIFT" --ref-fasta "$REF" \
        --total-pairs "$TOT" --a-all "$A_ALL" --a-pairs "$A_OK" --c-pairs "$C_OK" --c-ambig "$C_AMB" \
        --c-nuclear "$C_NUC" --genome-size "$GSIZE" --out-prefix "$S" \
        || { echo "变异判定失败"; FAILED="$FAILED $S"; continue; }

    # 5.7 一致序列
    bgzip -f "${S}_consensus.vcf" && tabix -f -p vcf "${S}_consensus.vcf.gz" \
      && bcftools consensus -f "$REF" "${S}_consensus.vcf.gz" 2> "${S}_consensus.log" \
         | sed "1s/.*/>${S}_mito_consensus/" > "${S}_mito_consensus.fa" \
      || { echo "一致序列失败"; FAILED="$FAILED $S"; continue; }

    if [ -s "${SUMMARY}.tmp" ]; then tail -n +2 "${S}_summary.tsv" >> "${SUMMARY}.tmp"; else cat "${S}_summary.tsv" > "${SUMMARY}.tmp"; fi
    rm -f "${S}_cand_1.fq.gz" "${S}_cand_2.fq.gz"     # 候选 reads 已用完；A.bam 保留，可重新导出
done
mv "${SUMMARY}.tmp" "$SUMMARY"

# ---------------------- 6. 跨样本汇总 --------------------------------
cd "$OUTROOT" || die "无法进入 $OUTROOT"
# 6.1 变异矩阵：每个变异位点在各样本中的主等位频率 / 次等位频率
python3 - $SAMPLES <<'EOF'
import sys, os
samples = sys.argv[1:]
rows = {}
for s in samples:
    f = os.path.join(s, s + "_sites.tsv")
    if not os.path.exists(f):
        continue
    hdr = None
    for line in open(f):
        x = line.rstrip("\n").split("\t")
        if hdr is None:
            hdr = x; continue
        d = dict(zip(hdr, x))
        alt = d["major"] if "major_variant" in d["cls"] else d["minor"]
        key = (int(d["pos"]), d["type"], d["ref"], alt)
        af = d["major_af"] if "major_variant" in d["cls"] else d["minor_af"]
        rows.setdefault(key, {})[s] = f'{d["cls"]}:{float(af):.3f}' + (":" + d["flags"] if d["flags"] != "." else "")
with open("variant_matrix.tsv", "w") as w:
    w.write("pos\ttype\tref\talt\t" + "\t".join(samples) + "\n")
    for k in sorted(rows):
        w.write("\t".join(map(str, k)) + "\t" + "\t".join(rows[k].get(s, ".") for s in samples) + "\n")
print("variant_matrix.tsv:", len(rows), "个位点")
EOF

# 6.2 WGBS 屏蔽表：任一样本的变异或异质性位点，及其前后 2 bp（会改变 CpG/CHG/CHH 背景）
awk -F'\t' -v c="$MITO_CHR" -v L="$MITO_LEN" 'NR>1 {
        s = $1 - 3; e = $1 + 2 + (length($3) > 1 ? length($3) - 1 : 0)
        if (s < 0) s = 0; if (e > L) e = L
        print c"\t"s"\t"e"\t"$2":"$3">"$4 }' variant_matrix.tsv \
  | sort -k2,2n -k3,3n > wgbs_mask.bed
# 6.3 不经亚硫酸氢盐处理时合并参考保留率 < 0.9 的 100 bp 窗口（任一样本）
for S in $SAMPLES; do
    [ -s "${S}/${S}_windows.tsv" ] && awk -F'\t' -v c="$MITO_CHR" -v s="$S" 'NR>1 && $6==0 && $5!="nan" && $5<0.9 {print c"\t"$1-1"\t"$2"\t"s":"$5}' "${S}/${S}_windows.tsv"
done | sort -k2,2n > numt_low_retention_windows.bed

echo
echo "[$(date)] 完成。"
[ -n "$FAILED" ] && echo "未完成样本:$FAILED（见 $LOG 和各样本目录下的 *.log）"
echo "请发回: $SUMMARY"
echo "        ${OUTROOT}/variant_matrix.tsv"
echo "        ${OUTROOT}/wgbs_mask.bed"
echo "        ${OUTROOT}/numt_low_retention_windows.bed"
