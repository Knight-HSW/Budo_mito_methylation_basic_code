#!/bin/bash
# ====================================================================
# 第 2b 步：全量数据线粒体甲基化比对（每个亚种用自己的参考）
#
#   高黎贡 DZD02 DZD_P HWQ_5 → 线粒体 Gaoligong_mito_consensus
#   不丹   XZ_LN YX_LN       → 线粒体 PQ740950.1（Budorcas_taxicolor_whitei.fasta）
#
# v2 流程（多样本并行）：
#   0  k-mer 预筛：bbduk 把每个原始 fastq 只读一遍，留下与"转换后线粒体序列"
#      （C→T、G→A 两种，高黎贡和不丹两条线粒体都放进去）共享 k-mer 的 read 对。
#      线粒体 reads 只占约 0.1%，后面 Bismark 只需处理这一小部分。
#   V  验证：先对第 1 步的 2000 万对抽样 reads 做同样的预筛，再比对到 PQ740950.1，
#      唯一比对数必须达到预实验结果的 99.5% 以上，否则该样本停止。
#      bowtie2 对每对 reads 的比对结果与其他 reads 无关，所以这个比例就是预筛丢失的比例。
#   A  预筛 reads 只比对本亚种线粒体
#   C  同一批预筛 reads 比对"核基因组 + 本亚种线粒体"，只保留唯一比对到线粒体的 read 对
#   之后：A、C 各自去重 → 提取甲基化（--CX --cytosine_report）→ 100 bp 窗口保留率
#
# 运行前安装 bbmap（只需一次，单独建环境，不改动 bismark 环境）：
#   conda create -y -n bbmap -c conda-forge -c bioconda bbmap
# 运行：
#   cd ${WORK_ROOT}/PBS
#   nohup bash step2b_mito_full_align.sh > step2b.nohup.out 2>&1 &
# 进度：${OUTROOT}/step2b.log（总日志）和 ${OUTROOT}/<样本>/<样本>.step2b.log（各样本）
# 结果：${OUTROOT}/step2b_summary.tsv、${OUTROOT}/window_retention_full.tsv、
#       ${OUTROOT}/prefilter_validation.tsv、各样本的 *_C_mito.deduplicated.CX_report.txt.gz 和 *.M-bias.txt
# 中断后重新运行会跳过已完成的步骤。
# 版本：v2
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
BBDUK=""               # 留空则自动查找：先找 PATH，再找 <conda>/envs/bbmap/bin/bbduk.sh
RAWROOT="${WORK_ROOT}/WGBS_Data"      # <样本>/<样本>_1.clean.fq.gz（只读）
PILOT="${WORK_ROOT}/Mito_pilot"        # 第 1 步结果（只读，用于验证）
STEP2A="${WORK_ROOT}/Mito_pilot_Gaoligong_ref"   # 第 2a 步结果（只读，用于验证）
OUTROOT="${WORK_ROOT}/Mito_full_v2"

SAMPLES="DZD02 DZD_P HWQ_5 XZ_LN YX_LN"
GAOLIGONG="DZD02 DZD_P HWQ_5"            # 其余样本按不丹处理

# 高黎贡参考（第 2a 步已建好）
G_MITO_DICT="${GENOME_ROOT}/Takin_Hu_genomic_Methylation/Takin_Mito_Gaoligong_Methylation_dict"
G_COMB_DIR="${GENOME_ROOT}/Takin_Genome_Mito_Gaoligong_Methylation_dict"
G_COMB_FA="${G_COMB_DIR}/Takin_chr_genome_plus_Gaoligong_mito.fa"
G_SEQ_MD5="3a85c9b63b259e1d29d61feec55ecea8"
# 不丹参考（第 1 步已建好）
B_MITO_DICT="${GENOME_ROOT}/Takin_Hu_genomic_Methylation/Takin_Mito_Methylation_dict"
B_COMB_DIR="${GENOME_ROOT}/Takin_Genome_Mito_Methylation_dict"
B_COMB_FA="${B_COMB_DIR}/Takin_chr_genome_plus_mito.fa"
B_SEQ_MD5="d847e82d58a34178294a8c35a6ad0e43"

THREADS=90             # 总线程上限
NPAR=5                 # 同时运行的样本数（内存不够时自动下调）
BBDUK_T=16             # 每个 bbduk 的线程数（主要受解压速度限制，再多用处不大）
BBDUK_MEM="8g"
KMER=27; HDIST=1       # k-mer 长度和允许的错配数
MIN_KEEP=0.995         # 验证阈值：预筛后唯一比对数 / 预实验唯一比对数
EXTRACT_PAR=4          # 每个样本的 bismark_methylation_extractor --parallel
LIBOPT=""; NINST=2     # 定向建库（第 1 步已确定）
WIN=100; EDGE_WIN=3

# ---------------------- 2. 环境与检查 --------------------------------
if [ "${CONDA_DEFAULT_ENV:-}" != "$CONDA_ENV" ]; then
    CONDA_BASE="$(conda info --base 2>/dev/null)"
    [ -f "$CONDA_BASE/etc/profile.d/conda.sh" ] || { echo "找不到 conda"; exit 1; }
    source "$CONDA_BASE/etc/profile.d/conda.sh"
    conda activate "$CONDA_ENV" || { echo "无法激活 $CONDA_ENV"; exit 1; }
fi
set -uo pipefail
die() { echo "[$(date)] 错误: $*" >&2; exit 1; }   # 写到 stderr，在 $(...) 中调用时也能看到
for t in bismark deduplicate_bismark bismark_methylation_extractor bowtie2 samtools flock; do
    command -v "$t" >/dev/null 2>&1 || die "找不到 $t"
done
if [ -z "$BBDUK" ]; then
    if command -v bbduk.sh >/dev/null 2>&1; then BBDUK=$(command -v bbduk.sh)
    else BBDUK="${CONDA_PREFIX%/envs/*}/envs/bbmap/bin/bbduk.sh"; fi
fi
[ -x "$BBDUK" ] || die "找不到 bbduk.sh（$BBDUK）。请先安装: conda create -y -n bbmap -c conda-forge -c bioconda bbmap"
BBDIR=$(dirname "$BBDUK")
PATH="${BBDIR}:$PATH" java -version >/dev/null 2>&1 || die "bbduk 需要 java，在 $BBDIR 和 PATH 中都没找到"

mkdir -p "$OUTROOT" || die "无法创建 $OUTROOT"
LOG="${OUTROOT}/step2b.log"
exec > >(tee -a "$LOG") 2>&1

NCPU=$(nproc); [ "$THREADS" -gt "$NCPU" ] && THREADS=$NCPU
echo "[$(date)] step2b_mito_full_align.sh v2.1 开始。核数 $NCPU，总线程 $THREADS，bbduk: $BBDUK"

exec 9> "${OUTROOT}/.step2b.lock"
flock -n 9 || die "已有 step2b_mito_full_align.sh 在运行（${OUTROOT}/.step2b.lock 被占用）"
OLDP=""
for p in $(pgrep -u "$(id -u)" -f 'bismark|bowtie2|bbduk' 2>/dev/null); do
    [ "$p" = "$$" ] && continue
    case "$(readlink "/proc/$p/cwd" 2>/dev/null)" in "$OUTROOT"*) OLDP="$OLDP $p" ;; esac
done
[ -n "$OLDP" ] && die "$OUTROOT 下还有旧任务的进程:$OLDP，请先 kill 后再运行"

# 参考检查：线粒体索引目录只有 1 条序列且 md5 正确；合并参考索引已建好且含该序列
mito_fa() { ls "$1"/*.fa "$1"/*.fasta "$1"/*.fna 2>/dev/null; }
check_ref() {   # $1 = 线粒体索引目录, $2 = 合并参考目录, $3 = 合并 fasta, $4 = 序列 md5；输出线粒体序列名
    local fa n chr md5 d
    fa=$(mito_fa "$1")
    n=$(echo "$fa" | grep -c .)
    [ "$n" -eq 1 ] || die "$1 中应只有 1 个 fasta，现有 $n 个"
    [ "$(grep -c '>' "$fa")" -eq 1 ] || die "$fa 应只有 1 条序列"
    chr=$(grep -m1 '>' "$fa" | tr -d '\r' | sed 's/^>//; s/[[:space:]].*//')
    md5=$(grep -v '>' "$fa" | tr -d '\r\n' | tr 'a-z' 'A-Z' | md5sum | cut -d' ' -f1)
    [ "$md5" = "$4" ] || die "$fa 序列 md5=$md5，应为 $4"
    for d in CT_conversion GA_conversion; do
        ls "$1/Bisulfite_Genome/${d}/"BS_*.rev.2.bt2* >/dev/null 2>&1 || die "线粒体索引不完整: $1"
        ls "$2/Bisulfite_Genome/${d}/"BS_*.rev.2.bt2* >/dev/null 2>&1 || die "合并参考索引不完整: $2"
    done
    [ -f "$2/index.done" ] || die "$2 没有 index.done，索引可能没建完"
    grep -q -m1 "^>${chr}\([[:space:]]\|$\)" "$3" || die "合并参考 $3 中没有 $chr"
    echo "$chr"
}
G_CHR=$(check_ref "$G_MITO_DICT" "$G_COMB_DIR" "$G_COMB_FA" "$G_SEQ_MD5") || exit 1
B_CHR=$(check_ref "$B_MITO_DICT" "$B_COMB_DIR" "$B_COMB_FA" "$B_SEQ_MD5") || exit 1
echo "高黎贡线粒体: $G_CHR；不丹线粒体: $B_CHR"

# 并行数与线程：每个样本同一时间最多 1 个 Bismark（2 个 bowtie2 实例）或 1 个 bbduk
AVAIL_GB=$(awk '/MemAvailable/{printf "%d", $2/1048576}' /proc/meminfo)
MAXPAR=$(( (AVAIL_GB - 40) / (NINST * 16 + 8) )); [ "$MAXPAR" -lt 1 ] && MAXPAR=1
[ "$NPAR" -gt "$MAXPAR" ] && { echo "可用内存 ${AVAIL_GB} GB 只够同时跑 $MAXPAR 个样本，已从 $NPAR 下调"; NPAR=$MAXPAR; }
BT2_P=$(( THREADS / (NPAR * NINST) )); [ "$BT2_P" -lt 1 ] && BT2_P=1
echo "同时运行 $NPAR 个样本；每个 Bismark ${NINST} 个 bowtie2 实例 × $BT2_P 线程；每个 bbduk $BBDUK_T 线程"

# 预筛用的 k-mer 参考：两条线粒体各做 C→T 和 G→A 转换（bbduk 默认同时匹配反向互补）
KREF="${OUTROOT}/mito_bisulfite_kmer_ref.fa"
mkref() {   # $1 = fasta, $2 = 名字前缀
    local seq
    seq=$(grep -v '>' "$1" | tr -d '\r\n' | tr 'a-z' 'A-Z')
    printf ">%s_CT\n%s\n>%s_GA\n%s\n" "$2" "$(echo "$seq" | tr C T)" "$2" "$(echo "$seq" | tr G A)"
}
{ mkref "$(mito_fa "$G_MITO_DICT")" Gaoligong; mkref "$(mito_fa "$B_MITO_DICT")" Bhutan; } > "${KREF}.tmp" \
    && mv "${KREF}.tmp" "$KREF" || die "写 $KREF 失败"
[ "$(grep -c '>' "$KREF")" -eq 4 ] || die "$KREF 应有 4 条序列"

# ---------------------- 3. 工具函数 ----------------------------------
uniq_pairs() { grep -m1 "Number of paired-end alignments with a unique best hit" "$1" | awk -F'\t' '{print $2}'; }
meth_n()   { grep -m1 "Total methylated C's in $2 context" "$1" | awk -F'\t' '{print $2}'; }
unmeth_n() { grep -m1 -E "Total (C to T conversions|unmethylated C's) in $2 context" "$1" | awk -F'\t' '{print $2}'; }
pct() { awk -v m="$1" -v u="$2" 'BEGIN{ if (m+u>0) printf "%.3f", 100*m/(m+u); else print "NA" }'; }
first_sq() { samtools view -H "$1" | awk '$1=="@SQ"{sub("SN:","",$2); print $2; exit}'; }
npairs_bam() { echo $(( $(samtools view -c -@ 4 "$1") / 2 )); }
nreads_fq() { echo $(( $(zcat "$1" | wc -l) / 4 )); }

# k-mer 预筛：$1 = R1, $2 = R2, $3 = 输出前缀；完成后 ${3}.done 内容为"输入对数 TAB 保留对数"
prefilter() {
    local F1=$1 F2=$2 O=$3 nin n1 n2
    [ -f "${O}.done" ] && [ -s "${O}_1.fq.gz" ] && [ -s "${O}_2.fq.gz" ] && return 0
    rm -f "${O}_1.fq.gz" "${O}_2.fq.gz" "${O}.done"
    echo "[$(date)]   k-mer 预筛 $(basename "$F1") 和 $(basename "$F2")"
    PATH="${BBDIR}:$PATH" "$BBDUK" -Xmx"$BBDUK_MEM" in1="$F1" in2="$F2" \
        outm1="${O}_1.fq.gz" outm2="${O}_2.fq.gz" ref="$KREF" k="$KMER" hdist="$HDIST" \
        threads="$BBDUK_T" ziplevel=2 overwrite=t > "${O}.bbduk.log" 2>&1 \
        || { echo "  bbduk 失败，见 ${O}.bbduk.log"; return 1; }
    nin=$(awk '/^Input:/{print $2; exit}' "${O}.bbduk.log")
    [ -n "$nin" ] || { echo "  无法从 ${O}.bbduk.log 读出输入 reads 数"; return 1; }
    n1=$(nreads_fq "${O}_1.fq.gz"); n2=$(nreads_fq "${O}_2.fq.gz")
    [ "$n1" -eq "$n2" ] && [ "$n1" -gt 0 ] || { echo "  预筛输出 R1 $n1 条、R2 $n2 条"; return 1; }
    printf "%d\t%d\n" $(( nin / 2 )) "$n1" > "${O}.done"
    echo "  输入 $(( nin / 2 )) 对，保留 $n1 对"
}

run_bismark() {   # $1 = 输出名, $2 = 参考目录, $3 = R1, $4 = R2；在当前目录下的单独子目录中运行
    local B=$1 G=$2 F1=$3 F2=$4 D nb nr
    if [ -s "${B}_pe.bam" ] && [ -n "$(uniq_pairs "${B}_PE_report.txt" 2>/dev/null)" ]; then
        echo "  $B 已完成，跳过"; return 0
    fi
    echo "[$(date)]   比对 $B"
    D="${PWD}/${B}.bismark_run"
    rm -rf "$D"; mkdir -p "$D/tmp"
    rm -f "${B}_pe.bam" "${B}_PE_report.txt"
    bismark --genome "$G" $LIBOPT -p "$BT2_P" -o "$D" --temp_dir "$D/tmp" \
        -1 "$F1" -2 "$F2" > "${B}.bismark.log" 2>&1 || return 1
    nb=$(find "$D" -maxdepth 1 -name '*_pe.bam' | wc -l)
    nr=$(find "$D" -maxdepth 1 -name '*_PE_report.txt' | wc -l)
    [ "$nb" -eq 1 ] && [ "$nr" -eq 1 ] || { echo "  $B: $D 中有 $nb 个 BAM、$nr 个报告（应各为 1）"; return 1; }
    mv "$D"/*_pe.bam "${B}_pe.bam" && mv "$D"/*_PE_report.txt "${B}_PE_report.txt" || return 1
    samtools quickcheck "${B}_pe.bam" || { echo "  ${B}_pe.bam 不完整"; return 1; }
    [ -n "$(uniq_pairs "${B}_PE_report.txt")" ] || { echo "  ${B}_PE_report.txt 中读不到唯一比对数"; return 1; }
    rm -rf "$D"
}

dedup_extract() {   # $1 = 前缀（${B}_pe.bam 已存在）, $2 = 线粒体索引目录
    local B=$1 G=$2 cx
    if [ ! -s "${B}.deduplicated.bam" ]; then
        deduplicate_bismark -p --bam -o "$B" "${B}_pe.bam" > "${B}.dedup.log" 2>&1 || { echo "  $B 去重失败"; return 1; }
    fi
    if [ ! -s "${B}.deduplicated_splitting_report.txt" ] || [ ! -s "${B}.deduplicated.CX_report.txt.gz" ]; then
        bismark_methylation_extractor -p --no_overlap --comprehensive --gzip --CX --cytosine_report \
            --genome_folder "$G" --parallel "$EXTRACT_PAR" -o . "${B}.deduplicated.bam" \
            > "${B}.extract.log" 2>&1 || { echo "  $B 提取失败"; return 1; }
        [ -s "${B}.deduplicated.CX_report.txt" ] && gzip -f "${B}.deduplicated.CX_report.txt"
    fi
    [ -s "${B}.deduplicated.CX_report.txt.gz" ] || { echo "  缺少 ${B}.deduplicated.CX_report.txt.gz"; return 1; }
    for cx in CpG CHG CHH; do
        [ -n "$(meth_n "${B}.deduplicated_splitting_report.txt" $cx)" ] && \
        [ -n "$(unmeth_n "${B}.deduplicated_splitting_report.txt" $cx)" ] || { echo "  无法从 $B 的 splitting report 读出 $cx 计数"; return 1; }
    done
}

window_ret() {   # $1 = 样本, $2 = 参考标签, $3 = A 去重 BAM, $4 = C 去重 BAM, $5 = 输出
    local S=$1 REF=$2 A=$3 C=$4 OUT=$5 CHR TMP
    CHR=$(first_sq "$A")
    [ "$(first_sq "$C")" = "$CHR" ] || { echo "  $A 与 $C 的线粒体序列名不同"; return 1; }
    TMP="${OUT}.work"; mkdir -p "$TMP"
    samtools sort -@ 4 -o "$TMP/A.bam" "$A" && samtools index "$TMP/A.bam" || return 1
    samtools sort -@ 4 -o "$TMP/C.bam" "$C" && samtools index "$TMP/C.bam" || return 1
    samtools depth -a -r "$CHR" "$TMP/A.bam" "$TMP/C.bam" \
      | awk -v w="$WIN" -v s="$S" -v r="$REF" 'BEGIN{OFS="\t"}
            { b=int(($2-1)/w); a[b]+=$3; c[b]+=$4; n[b]++; if (b>mx) mx=b }
            END{ for (i=0; i<=mx; i++) { ma=a[i]/n[i]; mc=c[i]/n[i]
                     printf "%s\t%s\t%d\t%d\t%.1f\t%.1f\t%s\n", s, r, i*w, i*w+n[i], ma, mc, (ma>0 ? sprintf("%.3f", mc/ma) : "NA") } }' \
      > "${OUT}.tmp" || return 1
    [ -s "${OUT}.tmp" ] || return 1
    mv "${OUT}.tmp" "$OUT"; rm -rf "$TMP"
}
win_stats() {   # 中位保留率、<0.9 的窗口数、窗口数（排除两端各 EDGE_WIN 个窗口）
    awk -F'\t' -v e="$EDGE_WIN" '{ r[NR]=$7 } END{ for (i=e+1; i<=NR-e; i++) if (r[i]!="NA") print r[i] }' "$1" \
      | sort -g \
      | awk '{ v[NR]=$1; if ($1+0 < 0.9) k++ }
             END{ if (NR==0) { printf "NA\t0\t0"; exit }
                  med=(NR%2 ? v[(NR+1)/2] : (v[NR/2]+v[NR/2+1])/2)
                  printf "%.3f\t%d\t%d", med, k+0, NR }'
}

# 验证预筛：抽样 reads → 预筛 → 比对 → 与未预筛的结果比较唯一比对数
# $1 = 样本, $2 = 标签, $3 = 线粒体索引目录, $4 = 未预筛时的 PE 报告
check_keep() {
    local S=$1 TAG=$2 G=$3 REP=$4 ref_u new_u ratio
    ref_u=$(uniq_pairs "$REP" 2>/dev/null)
    [ -n "$ref_u" ] || { echo "  找不到对照报告 $REP"; return 1; }
    run_bismark "${S}_subpf_${TAG}" "$G" "${S}_subpf_1.fq.gz" "${S}_subpf_2.fq.gz" || { echo "  验证比对失败"; return 1; }
    new_u=$(uniq_pairs "${S}_subpf_${TAG}_PE_report.txt")
    ratio=$(awk -v a="$new_u" -v b="$ref_u" 'BEGIN{ printf "%.4f", a/b }')
    printf "%s\t%s\t%s\t%s\t%s\n" "$S" "$TAG" "$ref_u" "$new_u" "$ratio" >> validation.tsv
    echo "  验证 $TAG: 未预筛 $ref_u 对，预筛后 $new_u 对，比例 $ratio"
    awk -v r="$ratio" -v m="$MIN_KEEP" 'BEGIN{ exit !(r >= m) }' \
        || { echo "  比例低于 $MIN_KEEP，预筛丢失过多，请把 KMER 改小（如 23）或 HDIST 改为 2 后重跑"; return 1; }
}
validate() {   # $1 = 样本；在 ${W}/validate 下进行
    local S=$1 V="${W}/validate" P1 P2
    if [ -f "${V}/validate.done" ]; then echo "  预筛验证已通过，跳过"; return 0; fi
    P1="${PILOT}/${S}/${S}_sub_1.fq.gz"; P2="${PILOT}/${S}/${S}_sub_2.fq.gz"
    [ -s "$P1" ] && [ -s "$P2" ] || { echo "  找不到第 1 步的抽样 reads: $P1"; return 1; }
    mkdir -p "$V"; cd "$V" || return 1
    rm -f validation.tsv
    prefilter "$P1" "$P2" "${V}/${S}_subpf" || return 1
    check_keep "$S" "PQ740950" "$B_MITO_DICT" "${PILOT}/${S}/${S}_A_mito_PE_report.txt" || return 1
    if [ -s "${STEP2A}/${S}/${S}_A2_gmito_PE_report.txt" ]; then
        check_keep "$S" "Gaoligong" "$G_MITO_DICT" "${STEP2A}/${S}/${S}_A2_gmito_PE_report.txt" || return 1
    fi
    touch validate.done
    cd "$W" || return 1
}

# ---------------------- 4. 单个样本的完整流程 ------------------------
process_sample() {
    local S=$1 SUB MDICT CDICT CHR R1 R2 A CN C NTOT NPF AU CM AD CD SA SC WF row cx
    if echo " $GAOLIGONG " | grep -q " $S "; then
        SUB="Gaoligong"; MDICT="$G_MITO_DICT"; CDICT="$G_COMB_DIR"; CHR="$G_CHR"
    else
        SUB="Bhutan";    MDICT="$B_MITO_DICT"; CDICT="$B_COMB_DIR"; CHR="$B_CHR"
    fi
    echo "[$(date)] ===== $S 开始：亚种 $SUB，线粒体参考 $CHR ====="
    W="${OUTROOT}/${S}"; mkdir -p "$W"; cd "$W" || return 1
    R1="${RAWROOT}/${S}/${S}_1.clean.fq.gz"; R2="${RAWROOT}/${S}/${S}_2.clean.fq.gz"
    [ -s "$R1" ] && [ -s "$R2" ] || { echo "找不到 $R1 或 $R2"; return 1; }

    # V：在抽样 reads 上验证预筛
    validate "$S" || { echo "$S 预筛验证未通过"; return 1; }

    # 0：全量 reads 预筛
    prefilter "$R1" "$R2" "${W}/${S}_pf" || return 1
    read -r NTOT NPF < "${S}_pf.done"
    echo "  全量 $NTOT 对，预筛保留 $NPF 对"

    # A：只比对本亚种线粒体
    A="${S}_A_mito"
    run_bismark "$A" "$MDICT" "${S}_pf_1.fq.gz" "${S}_pf_2.fq.gz" || { echo "A 比对失败，见 ${W}/${A}.bismark.log"; return 1; }
    [ "$(first_sq "${A}_pe.bam")" = "$CHR" ] || { echo "${A}_pe.bam 的序列名不是 $CHR"; return 1; }
    AU=$(uniq_pairs "${A}_PE_report.txt")

    # C：比对合并参考，只保留线粒体
    CN="${S}_C_nucmito"; C="${S}_C_mito"
    if [ ! -s "${C}_pe.bam" ]; then
        run_bismark "$CN" "$CDICT" "${S}_pf_1.fq.gz" "${S}_pf_2.fq.gz" || { echo "C 比对失败，见 ${W}/${CN}.bismark.log"; return 1; }
        samtools view -h "${CN}_pe.bam" \
          | awk -v c="$CHR" -F'\t' '/^@/ { if ($1=="@SQ" && $2!="SN:"c) next; print; next } $3==c' \
          | samtools view -b -@ 4 -o "${C}_pe.bam.tmp" - \
          && mv "${C}_pe.bam.tmp" "${C}_pe.bam" || { echo "C 过滤失败"; rm -f "${C}_pe.bam.tmp"; return 1; }
        rm -f "${CN}_pe.bam"
    fi
    CM=$(npairs_bam "${C}_pe.bam")
    [ "$CM" -gt 0 ] || { echo "C 中没有线粒体 read 对"; return 1; }

    # 去重、提取
    dedup_extract "$A" "$MDICT" || return 1
    dedup_extract "$C" "$MDICT" || return 1

    # 窗口保留率
    WF="${OUTROOT}/windows/${S}.tsv"
    [ -s "$WF" ] || window_ret "$S" "$CHR" "${A}.deduplicated.bam" "${C}.deduplicated.bam" "$WF" \
        || { echo "窗口统计失败"; return 1; }

    # 汇总行
    AD=$(npairs_bam "${A}.deduplicated.bam"); CD=$(npairs_bam "${C}.deduplicated.bam")
    SA="${A}.deduplicated_splitting_report.txt"; SC="${C}.deduplicated_splitting_report.txt"
    row=$(awk -v s="$S" -v sb="$SUB" -v r="$CHR" -v nt="$NTOT" -v np="$NPF" -v au="$AU" -v ad="$AD" -v cm="$CM" -v cd="$CD" 'BEGIN{
        printf "%s\t%s\t%s\t%d\t%d\t%.3f\t%d\t%d\t%.1f\t%d\t%.1f\t%d", s, sb, r, nt, np, 100*np/nt, au, ad, 100*(1-ad/au), cm, 100*cm/au, cd }')
    row="${row}\t$(pct "$(meth_n "$SA" CpG)" "$(unmeth_n "$SA" CpG)")"
    for cx in CpG CHG CHH; do row="${row}\t$(pct "$(meth_n "$SC" $cx)" "$(unmeth_n "$SC" $cx)")"; done
    row="${row}\t$(( $(meth_n "$SC" CpG) + $(unmeth_n "$SC" CpG) ))\t$(( $(meth_n "$SC" CHH) + $(unmeth_n "$SC" CHH) ))"
    row="${row}\t$(win_stats "$WF")"
    echo -e "$row" > "${W}/summary_row.tsv"
    echo -e "$row"
    echo "[$(date)] ===== $S 完成 ====="
}

# ---------------------- 5. 多样本并行 --------------------------------
mkdir -p "${OUTROOT}/windows"
trap 'echo "[$(date)] 收到中断信号，停止所有样本任务"; trap - INT TERM; kill 0' INT TERM
PIDS=""
for S in $SAMPLES; do
    while [ "$(jobs -rp | wc -l)" -ge "$NPAR" ]; do sleep 20; done
    mkdir -p "${OUTROOT}/${S}"
    rm -f "${OUTROOT}/${S}/summary_row.tsv"
    echo "[$(date)] 启动 $S（日志 ${OUTROOT}/${S}/${S}.step2b.log）"
    ( process_sample "$S" ) >> "${OUTROOT}/${S}/${S}.step2b.log" 2>&1 &
    PIDS="$PIDS $!"
    sleep 5
done
# v2.1：只等样本任务本身。不带参数的 wait 在部分 bash 版本中会连 tee（日志的进程替换）一起等，
# tee 要等主脚本结束才退出，于是主脚本永远停在这里，汇总不会执行。
for p in $PIDS; do wait "$p"; done
echo "[$(date)] 所有样本任务已结束，开始汇总"

# ---------------------- 6. 汇总 --------------------------------------
SUMMARY="${OUTROOT}/step2b_summary.tsv"
echo -e "sample\tsubspecies\tmito_ref\tpairs_total\tpairs_prefiltered\tprefiltered_pct\tA_unique\tA_dedup_pairs\tA_dup_pct\tC_mito_pairs\tC_retained_pct\tC_dedup_pairs\tA_CpG\tC_CpG\tC_CHG\tC_CHH\tC_CpG_calls\tC_CHH_calls\twin_median\twin_lt0.9\twin_n" > "$SUMMARY"
VAL="${OUTROOT}/prefilter_validation.tsv"
echo -e "sample\treference\tunique_pairs_no_prefilter\tunique_pairs_prefilter\tratio" > "$VAL"
FAILED=""
for S in $SAMPLES; do
    [ -s "${OUTROOT}/${S}/validate/validation.tsv" ] && cat "${OUTROOT}/${S}/validate/validation.tsv" >> "$VAL"
    if [ -s "${OUTROOT}/${S}/summary_row.tsv" ]; then cat "${OUTROOT}/${S}/summary_row.tsv" >> "$SUMMARY"
    else FAILED="$FAILED $S"; fi
done
ALLW="${OUTROOT}/window_retention_full.tsv"
{ echo -e "sample\treference\tstart0\tend\tmean_depth_A\tmean_depth_C\tretained"; cat "${OUTROOT}/windows/"*.tsv 2>/dev/null; } > "$ALLW"

echo; echo "[$(date)] 全部结束"
column -t "$VAL"; echo
column -t "$SUMMARY"
[ -n "$FAILED" ] && echo "未完成样本:$FAILED（见 ${OUTROOT}/<样本>/<样本>.step2b.log）"
echo "请发送: $SUMMARY、$VAL、$ALLW，以及各样本目录下的"
echo "  <样本>_C_mito.deduplicated.CX_report.txt.gz 和 <样本>_C_mito.deduplicated.M-bias.txt"
