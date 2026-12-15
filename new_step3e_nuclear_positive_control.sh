#!/bin/bash
# ====================================================================
# 第 3e 步：核基因组阳性对照 + 核基因组 M-bias
#
#   每个样本从预实验的 2000 万对抽样 reads 中取前 NPAIRS 对，比对到本样本自己的
#   "核基因组 + 线粒体"合并参考，去掉线粒体 reads 后去重、提取甲基化。
#   预期：核 CpG 约 70% 以上，核 CHH 与 lambda 背景同一水平（约 0.5%）。
#   这说明同一批文库、同一套流程能检出甲基化；线粒体的阴性结果因此可信。
#   核 M-bias 数据量大，用来确定最终的 --ignore / --ignore_r2 参数。
#
#   只读：预实验抽样 reads、合并参考索引。输出：Mito_own_v3/nuclear_control/
#   用法：conda activate bismark; nohup bash step3e_nuclear_positive_control.sh &
# ====================================================================

# ---------------------------------------------------------------------------
# 根目录：用环境变量覆盖，不必改脚本本体
#   WORK_ROOT    结果与 reads 根目录（服务器 17T 盘上的位置）
#   GENOME_ROOT  参考基因组根目录（服务器 20T 盘上的位置）
# ---------------------------------------------------------------------------
WORK_ROOT="${WORK_ROOT:-$HOME/takin_work}"
GENOME_ROOT="${GENOME_ROOT:-$HOME/takin_genome}"


CONDA_ENV="bismark"
PILOT="${WORK_ROOT}/Mito_pilot"      # <样本>/<样本>_sub_1.fq.gz
OUTROOT="${WORK_ROOT}/Mito_own_v3/nuclear_control"
SAMPLES="DZD02 DZD_P HWQ_5 XZ_LN YX_LN"
PREP_DIR="${GENOME_ROOT}/Takin_own_mito_refs/prep"   # 第 3a 步输出（refs_manifest.tsv）
REFROOT="${GENOME_ROOT}/Takin_own_mito_refs"         # 第 3b 步：<样本>/comb = 核基因组 + 本样本线粒体
NPAIRS=2000000         # 每个样本用的 read 对数
THREADS=90
NPAR=5
NINST=2                # 定向建库

# ---------------------- 环境 ----------------------------------------
if [ "${CONDA_DEFAULT_ENV:-}" != "$CONDA_ENV" ]; then
    CONDA_BASE="$(conda info --base 2>/dev/null)"
    [ -f "$CONDA_BASE/etc/profile.d/conda.sh" ] || { echo "找不到 conda"; exit 1; }
    source "$CONDA_BASE/etc/profile.d/conda.sh"
    conda activate "$CONDA_ENV" || { echo "无法激活 $CONDA_ENV"; exit 1; }
fi
set -uo pipefail
die() { echo "[$(date)] 错误: $*" >&2; exit 1; }
for t in bismark deduplicate_bismark bismark_methylation_extractor bowtie2 samtools flock; do
    command -v "$t" >/dev/null 2>&1 || die "找不到 $t"
done
mkdir -p "$OUTROOT" || die "无法创建 $OUTROOT"
exec 9> "${OUTROOT}/.step3e.lock"; flock -n 9 || die "已有第 3e 步在运行"
LOG="${OUTROOT}/step3e.log"
echo "[$(date)] step3e 开始" | tee -a "$LOG"

MAN="${PREP_DIR}/refs_manifest.tsv"
[ -s "$MAN" ] || die "找不到 $MAN（先运行第 3a 步）"
man_get() { awk -F'\t' -v s="$1" -v k="$2" 'NR==1{for(i=1;i<=NF;i++) c[$i]=i; next} $1==s{print $c[k]; exit}' "$MAN"; }
for S in $SAMPLES; do
    D="${REFROOT}/${S}/comb"
    [ -f "$D/index.done" ] || die "$D 没有 index.done（先运行第 3b 步）"
    CHR=$(man_get "$S" seqid); [ -n "$CHR" ] || die "refs_manifest.tsv 中没有 $S"
    n=$(cat "$D"/*.fa "$D"/*.fasta 2>/dev/null | grep -c "^>${CHR}\([[:space:]]\|$\)")
    [ "$n" -eq 1 ] || die "$D 的 fasta 中 $CHR 出现 $n 次（应为 1）"
done
AVAIL_GB=$(awk '/MemAvailable/{printf "%d", $2/1048576}' /proc/meminfo)
MAXPAR=$(( (AVAIL_GB - 40) / (NINST * 16 + 8) ))   # 与第 3c 步相同的内存估算
[ "$MAXPAR" -lt 1 ] && MAXPAR=1
[ "$NPAR" -gt "$MAXPAR" ] && NPAR=$MAXPAR
BT2_P=$(( THREADS / (NPAR * NINST) )); [ "$BT2_P" -lt 1 ] && BT2_P=1
echo "可用内存 ${AVAIL_GB} GB；同时 $NPAR 个样本，每个 bowtie2 实例 $BT2_P 线程" | tee -a "$LOG"

meth_n()   { grep -m1 "Total methylated C's in $2 context" "$1" | awk -F'\t' '{print $2}'; }
unmeth_n() { grep -m1 -E "Total (C to T conversions|unmethylated C's) in $2 context" "$1" | awk -F'\t' '{print $2}'; }
pct() { awk -v m="$1" -v u="$2" 'BEGIN{ if (m+u>0) printf "%.3f", 100*m/(m+u); else print "NA" }'; }

# ---------------------- 每个样本 ------------------------------------
one_sample() {
    local S=$1 W COMB CHR NL B D SR row cx m u
    W="${OUTROOT}/${S}"; mkdir -p "$W"; cd "$W" || return 1
    COMB="${REFROOT}/${S}/comb"; CHR=$(man_get "$S" seqid)
    echo "[$(date)] ===== $S 开始（参考 $COMB）====="

    # 1. 取前 NPAIRS 对
    NL=$(( NPAIRS * 4 ))
    if [ ! -f sub.done ]; then
        for r in 1 2; do
            [ -s "${PILOT}/${S}/${S}_sub_${r}.fq.gz" ] || { echo "缺少 ${PILOT}/${S}/${S}_sub_${r}.fq.gz"; return 1; }
            ( zcat "${PILOT}/${S}/${S}_sub_${r}.fq.gz" | head -n "$NL" | gzip -1 > "${S}_nc_${r}.fq.gz" ) || true
        done
        [ "$(zcat "${S}_nc_1.fq.gz" | wc -l)" -eq "$(zcat "${S}_nc_2.fq.gz" | wc -l)" ] || { echo "R1/R2 行数不同"; return 1; }
        touch sub.done
    fi

    # 2. 比对合并参考（独立子目录，避免 --multicore/--basename 问题）
    B="${S}_nuc"
    if [ ! -s "${B}_pe.bam" ]; then
        D="${W}/${B}.bismark_run"; rm -rf "$D"; mkdir -p "$D/tmp"
        bismark --genome "$COMB" -p "$BT2_P" -o "$D" --temp_dir "$D/tmp" \
            -1 "${S}_nc_1.fq.gz" -2 "${S}_nc_2.fq.gz" > "${B}.bismark.log" 2>&1 || { echo "比对失败，见 ${B}.bismark.log"; return 1; }
        [ "$(ls "$D"/*_pe.bam 2>/dev/null | wc -l)" -eq 1 ] || { echo "$D 中 BAM 数不为 1"; return 1; }
        mv "$D"/*_PE_report.txt "${B}_PE_report.txt" && mv "$D"/*_pe.bam "${B}_pe.bam" || return 1
        samtools quickcheck "${B}_pe.bam" || { echo "${B}_pe.bam 不完整"; return 1; }
        rm -rf "$D"
    fi

    # 3. 去掉线粒体 reads（只留核基因组），去重
    if [ ! -s "${B}only.deduplicated.bam" ]; then
        samtools view -h "${B}_pe.bam" | awk -v c="$CHR" '/^@/ || $3 != c' \
            | samtools view -b -@ 4 -o "${B}only_pe.bam" - || return 1
        deduplicate_bismark -p --bam "${B}only_pe.bam" > "${B}.dedup.log" 2>&1 || { echo "去重失败"; return 1; }
        [ -s "${B}only_pe.deduplicated.bam" ] && mv "${B}only_pe.deduplicated.bam" "${B}only.deduplicated.bam"
        [ -s "${B}only.deduplicated.bam" ] || { echo "找不到去重 BAM"; return 1; }
    fi

    # 4. 提取（不截端，M-bias 用来决定截端）；只要 splitting report 和 M-bias
    SR="${B}only.deduplicated_splitting_report.txt"
    if [ ! -s "$SR" ]; then
        bismark_methylation_extractor -p --no_overlap --comprehensive --parallel 4 \
            -o . "${B}only.deduplicated.bam" > "${B}.extract.log" 2>&1 || { echo "提取失败"; return 1; }
        rm -f CpG_context_* CHG_context_* CHH_context_*     # 逐 read 文件很大，不需要
    fi

    row="$S\t$(grep -m1 'Number of paired-end alignments with a unique best hit' "${B}_PE_report.txt" | awk -F'\t' '{print $2}')"
    for cx in CpG CHG CHH; do
        m=$(meth_n "$SR" $cx); u=$(unmeth_n "$SR" $cx)
        [ -n "$m" ] && [ -n "$u" ] || { echo "读不出 $cx 计数"; return 1; }
        row="$row\t$(pct "$m" "$u")\t$(( m + u ))"
    done
    echo -e "$row" > row.tsv
    rm -f "${B}only_pe.bam" "${S}_nc_1.fq.gz" "${S}_nc_2.fq.gz"
    echo "[$(date)] ===== $S 完成：$(cat row.tsv) ====="
}

PIDS=""
trap 'trap - INT TERM; kill 0' INT TERM
for S in $SAMPLES; do
    while [ "$(jobs -rp | wc -l)" -ge "$NPAR" ]; do sleep 20; done
    mkdir -p "${OUTROOT}/${S}"; rm -f "${OUTROOT}/${S}/row.tsv"
    echo "[$(date)] 启动 $S" | tee -a "$LOG"
    ( one_sample "$S" ) >> "${OUTROOT}/${S}/${S}.step3e.log" 2>&1 &
    PIDS="$PIDS $!"
    sleep 5
done
for p in $PIDS; do wait "$p"; done

OUT="${OUTROOT}/step3e_nuclear_summary.tsv"
echo -e "sample\tunique_pairs\tnuc_CpG_pct\tnuc_CpG_calls\tnuc_CHG_pct\tnuc_CHG_calls\tnuc_CHH_pct\tnuc_CHH_calls" > "$OUT"
for S in $SAMPLES; do
    if [ -s "${OUTROOT}/${S}/row.tsv" ]; then cat "${OUTROOT}/${S}/row.tsv" >> "$OUT"
    else echo "$S 未完成，见 ${OUTROOT}/${S}/${S}.step3e.log" | tee -a "$LOG"; fi
done
echo "[$(date)] 全部结束" | tee -a "$LOG"
column -t "$OUT" | tee -a "$LOG"
echo "请发送: $OUT 和各样本目录下的 *_nuconly.deduplicated.M-bias.txt" | tee -a "$LOG"
