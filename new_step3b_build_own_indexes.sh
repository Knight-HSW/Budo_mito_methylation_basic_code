#!/bin/bash
# ====================================================================
# 第 3b 步：为每个样本用它自己的组装线粒体基因组建 Bismark 索引
#
#   每个样本两套索引（序列名保持组装 fasta 原名，与 refs_manifest.tsv 一致）：
#     ${REFROOT}/<样本>/mito/  只有本样本线粒体            → 第 3c 步比对 A
#     ${REFROOT}/<样本>/comb/  核基因组 + 本样本线粒体     → 第 3c 步比对 C、第 3e 步、WGS 第 3w 步
#   合并参考里只放本样本自己的一条线粒体。不能把 5 条线粒体放进同一个索引：
#   它们之间只差 0–197 bp，reads 会在几条几乎相同的序列间多重比对，MAPQ 变为 0。
#
#   DZD02 与 HWQ_5 的组装序列完全相同（md5 相同），但序列名不同，仍各建一套，
#   这样 CX report 中的染色体名与样本一一对应，后面不需要改名。
#
# 资源：线粒体索引每个约 1 分钟；合并索引每个约 2–4 小时、约 40 GB 磁盘（与第 2a 步相同的估计）。
#   5 个合并索引共约 200 GB。BWA=1（默认）时再为合并 fasta 建 bwa 索引（每个约 1–2 小时、约 5 GB），
#   第 3w 步（WGS）的 C 比对要用；第 3d 步需要 3w 的 wgbs_mask.bed，所以 BWA 必须为 1。
#   磁盘合计约 230 GB（REFROOT 所在分区）。
#
# 运行：
#   conda activate bismark
#   cd ${WORK_ROOT}/PBS
#   nohup bash step3b_build_own_indexes.sh > step3b.nohup.out 2>&1 &
# 中断后重新运行会跳过已完成（有 index.done）的索引。
# ====================================================================

# ---------------------------------------------------------------------------
# 根目录：用环境变量覆盖，不必改脚本本体
#   WORK_ROOT    结果与 reads 根目录（服务器 17T 盘上的位置）
#   GENOME_ROOT  参考基因组根目录（服务器 20T 盘上的位置）
# ---------------------------------------------------------------------------
WORK_ROOT="${WORK_ROOT:-$HOME/takin_work}"
GENOME_ROOT="${GENOME_ROOT:-$HOME/takin_genome}"


# ---------------------- 1. 配置（只改这里） --------------------------
CONDA_ENV="bismark"
PREP_DIR="${GENOME_ROOT}/Takin_own_mito_refs/prep"    # 第 3a 步的 --outdir（含 refs_manifest.tsv）
REFROOT="${GENOME_ROOT}/Takin_own_mito_refs"          # 新建，索引放这里
NUC_FA="${GENOME_ROOT}/Takin_Hu_genomic/Takin_chr_genome.fasta"   # 核基因组（只读）
SAMPLES="DZD02 DZD_P HWQ_5 XZ_LN YX_LN"
THREADS=48             # 建合并索引的总线程
NPAR=2                 # 同时建几个合并索引（每个约需 20–30 GB 内存）
MIN_FREE_GB=45         # 每个合并索引需要的空闲磁盘
BWA=1                  # 1 = 同时为合并 fasta 建 bwa 索引（第 3w 步 WGS 必需，不要改成 0）

# ---------------------- 2. 环境与检查 --------------------------------
if [ "${CONDA_DEFAULT_ENV:-}" != "$CONDA_ENV" ]; then
    CONDA_BASE="$(conda info --base 2>/dev/null)"
    [ -f "$CONDA_BASE/etc/profile.d/conda.sh" ] || { echo "找不到 conda"; exit 1; }
    source "$CONDA_BASE/etc/profile.d/conda.sh"
    conda activate "$CONDA_ENV" || { echo "无法激活 $CONDA_ENV"; exit 1; }
fi
set -uo pipefail
die() { echo "[$(date)] 错误: $*" >&2; exit 1; }
for t in bismark_genome_preparation bowtie2-build samtools md5sum flock; do
    command -v "$t" >/dev/null 2>&1 || die "找不到 $t"
done
[ "$BWA" = 1 ] && { command -v bwa >/dev/null 2>&1 || die "BWA=1 但找不到 bwa"; }
MAN="${PREP_DIR}/refs_manifest.tsv"
[ -s "$MAN" ] || die "找不到 $MAN（先运行第 3a 步 step3a_prepare_own_refs.py）"
[ -s "$NUC_FA" ] || die "找不到核基因组 $NUC_FA"
mkdir -p "$REFROOT" || die "无法创建 $REFROOT"
LOG="${REFROOT}/step3b_build_indexes.log"
exec > >(tee -a "$LOG") 2>&1
exec 9> "${REFROOT}/.step3b.lock"; flock -n 9 || die "已有第 3b 步在运行"
echo "[$(date)] step3b 开始"

# 从 manifest 取某样本的某一列：$1 = 样本，$2 = 列名
man_get() {
    awk -F'\t' -v s="$1" -v c="$2" 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} $1==s{print $h[c]; f=1} END{exit !f}' "$MAN"
}
seq_md5() { grep -v '>' "$1" | tr -d '\r\n' | tr 'a-z' 'A-Z' | md5sum | cut -d' ' -f1; }
check_index() {   # $1 = 索引目录
    local d
    for d in CT_conversion GA_conversion; do
        ls "$1/Bisulfite_Genome/${d}/"BS_*.rev.2.bt2* >/dev/null 2>&1 || return 1
    done
}

# 核基因组序列名（检查与线粒体名不冲突）
NUC_LEN="${REFROOT}/nuclear_seq_lengths.tsv"
if [ ! -s "$NUC_LEN" ]; then
    awk '/^>/{if (n) print n"\t"l; n=substr($1,2); l=0; next} {gsub(/\r/,""); l+=length($0)} END{print n"\t"l}' "$NUC_FA" \
        > "${NUC_LEN}.tmp" && mv "${NUC_LEN}.tmp" "$NUC_LEN" || die "读取核基因组失败"
fi
NNUC=$(wc -l < "$NUC_LEN")
echo "核基因组 $NNUC 条序列"

# 先检查全部样本，任何一个有问题都不开始
for S in $SAMPLES; do
    FA=$(man_get "$S" fasta) || die "manifest 中没有 $S"
    CHR=$(man_get "$S" seqid); MD5=$(man_get "$S" md5); LEN=$(man_get "$S" length)
    [ -s "$FA" ] || die "$S: 找不到 $FA"
    [ "$(grep -c '>' "$FA")" -eq 1 ] || die "$FA 应只有 1 条序列"
    [ "$(grep -m1 '>' "$FA" | tr -d '\r' | sed 's/^>//; s/[[:space:]].*//')" = "$CHR" ] || die "$FA 序列名不是 $CHR"
    [ "$(seq_md5 "$FA")" = "$MD5" ] || die "$FA 的 md5 与 manifest 不符"
    awk -F'\t' -v c="$CHR" '$1==c{f=1} END{exit !f}' "$NUC_LEN" && die "核基因组中已有同名序列 $CHR"
    echo "$S: $CHR  ${LEN} bp  md5 $MD5"
done

# ---------------------- 3. 线粒体索引（快，串行） --------------------
for S in $SAMPLES; do
    D="${REFROOT}/${S}/mito"
    if [ -f "${D}/index.done" ] && check_index "$D"; then echo "$S 线粒体索引已有，跳过"; continue; fi
    rm -rf "$D"; mkdir -p "$D" || die "无法创建 $D"
    tr -d '\r' < "$(man_get "$S" fasta)" | awk 'NF > 0' > "${D}/${S}_mito.fa" || die "写 ${D}/${S}_mito.fa 失败"
    bismark_genome_preparation --bowtie2 "$D" > "${D}/genome_preparation.log" 2>&1 \
        || die "$S 线粒体索引失败，见 ${D}/genome_preparation.log"
    check_index "$D" || die "$S 线粒体索引不完整"
    samtools faidx "${D}/${S}_mito.fa"
    echo "$(date '+%F %T')  $(man_get "$S" seqid)  $(man_get "$S" md5)" > "${D}/index.done"
    echo "[$(date)] $S 线粒体索引完成"
done

# ---------------------- 4. 合并索引（慢，NPAR 个并行） ---------------
BT_PAR=$(( THREADS / NPAR / 2 )); [ "$BT_PAR" -lt 1 ] && BT_PAR=1
build_comb() {   # $1 = 样本
    local S=$1 D CF CHR
    D="${REFROOT}/${S}/comb"; CF="${D}/Takin_chr_genome_plus_${S}_mito.fa"; CHR=$(man_get "$S" seqid)
    if [ -f "${D}/index.done" ] && check_index "$D"; then
        echo "$S 合并索引已有，跳过"
    else
        rm -rf "$D"; mkdir -p "$D" || return 1
        FREE_GB=$(df -P -BG "$D" | awk 'NR==2{gsub("G","",$4); print $4}')
        [ "$FREE_GB" -ge "$MIN_FREE_GB" ] || { echo "$S: $D 可用空间 ${FREE_GB} GB，不足 $MIN_FREE_GB GB"; return 1; }
        echo "[$(date)] $S 写合并 fasta（核 $NNUC 条 + $CHR）"
        { tr -d '\r' < "$NUC_FA"; echo; tr -d '\r' < "$(man_get "$S" fasta)"; echo; } | awk 'NF > 0' > "${CF}.tmp" || return 1
        [ "$(grep -c '>' "${CF}.tmp")" -eq $((NNUC + 1)) ] || { echo "$S 合并 fasta 序列数不对"; return 1; }
        mv "${CF}.tmp" "$CF"
        echo "[$(date)] $S 建合并 Bismark 索引"
        bismark_genome_preparation --bowtie2 --parallel "$BT_PAR" "$D" > "${D}/genome_preparation.log" 2>&1 \
            || { echo "$S 合并索引失败，见 ${D}/genome_preparation.log"; return 1; }
        check_index "$D" || { echo "$S 合并索引不完整"; return 1; }
        samtools faidx "$CF" || return 1
        cp "$NUC_LEN" "${D}/nuclear_seq_lengths.tsv"
        echo "$(date '+%F %T')  核 ${NNUC} 条 + ${CHR}  $(man_get "$S" md5)" > "${D}/index.done"
        echo "[$(date)] $S 合并 Bismark 索引完成"
    fi
    if [ "$BWA" = 1 ] && [ ! -s "${CF}.bwt" ]; then
        echo "[$(date)] $S 建 bwa 索引"
        bwa index "$CF" > "${D}/bwa_index.log" 2>&1 || { echo "$S bwa 索引失败，见 ${D}/bwa_index.log"; return 1; }
        echo "[$(date)] $S bwa 索引完成"
    fi
}
PIDS=""; NAMES=""
for S in $SAMPLES; do
    while [ "$(jobs -rp | wc -l)" -ge "$NPAR" ]; do sleep 60; done
    ( build_comb "$S" ) > "${REFROOT}/${S}.step3b.log" 2>&1 &
    PIDS="$PIDS $!"; NAMES="$NAMES $S"
    echo "[$(date)] 启动 $S 合并索引（日志 ${REFROOT}/${S}.step3b.log）"
    sleep 5
done
set -- $NAMES; FAILED=""
for p in $PIDS; do wait "$p" || FAILED="$FAILED $1"; shift; done

echo; echo "[$(date)] 结束"
for S in $SAMPLES; do
    printf "%s\tmito:%s\tcomb:%s\n" "$S" \
        "$([ -f "${REFROOT}/${S}/mito/index.done" ] && echo OK || echo 缺)" \
        "$([ -f "${REFROOT}/${S}/comb/index.done" ] && echo OK || echo 缺)"
done
[ -n "$FAILED" ] && { echo "未完成:$FAILED（见 ${REFROOT}/<样本>.step3b.log）"; exit 1; }
exit 0
