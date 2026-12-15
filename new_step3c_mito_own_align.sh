#!/bin/bash
# ====================================================================
# 第 3c 步：全量 WGBS 线粒体比对 —— 每个样本用它自己的组装线粒体基因组作参考
#
#   与第 2b 步（v2.1）的流程相同，参考只用样本自己的组装：
#     每个样本 → 自己的组装序列（refs_manifest.tsv 中的 seqid）
#   0  k-mer 预筛：k-mer 参考由 5 条组装序列各做 C→T、G→A 转换（共 10 条）
#   V  验证：第 1 步的 2000 万对抽样 reads，不预筛和预筛后各比对一次本样本线粒体，
#      唯一比对数之比必须 >= MIN_KEEP（两边都用本样本组装重新比对）
#   A  预筛 reads 只比对本样本线粒体
#   C  同一批 reads 比对"核基因组 + 本样本线粒体"，只保留唯一比对到线粒体的 read 对（正式结果）
#   之后：A、C 各自去重 → 提取甲基化（--CX --cytosine_report）→ 100 bp 窗口保留率（C/A）
#   保留未去重的 <样本>_C_mito_pe.bam，供第 3f 步去重影响分析。
#
# 前提：第 3a 步（step3a_prepare_own_refs.py）和第 3b 步（step3b_build_own_indexes.sh）已完成。
# 运行：
#   cd ${WORK_ROOT}/PBS
#   nohup bash step3c_mito_own_align.sh > step3c.nohup.out 2>&1 &
# 进度：${OUTROOT}/step3c.log 和 ${OUTROOT}/<样本>/<样本>.step3c.log
# 结果：${OUTROOT}/step3c_summary.tsv、window_retention_full.tsv、prefilter_validation.tsv，
#       各样本的 *_C_mito.deduplicated.CX_report.txt.gz 和 *.M-bias.txt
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
CONDA_ENV="bismark"
BBDUK=""               # 留空则自动查找：先找 PATH，再找 <conda>/envs/bbmap/bin/bbduk.sh
RAWROOT="${WORK_ROOT}/WGBS_Data"      # <样本>/<样本>_1.clean.fq.gz（只读）
PILOT="${WORK_ROOT}/Mito_pilot"        # 第 1 步抽样 reads（只读，用于验证）
PREP_DIR="${GENOME_ROOT}/Takin_own_mito_refs/prep"        # 第 3a 步输出（refs_manifest.tsv）
REFROOT="${GENOME_ROOT}/Takin_own_mito_refs"              # 第 3b 步索引：<样本>/mito、<样本>/comb
OUTROOT="${WORK_ROOT}/Mito_own_v3"     # 新目录，不覆盖 Mito_full_v2

SAMPLES="DZD02 DZD_P HWQ_5 XZ_LN YX_LN"
GAOLIGONG="DZD02 DZD_P HWQ_5"            # 只用于汇总表的分组标签，其余为 Bhutan

THREADS=90             # 总线程上限
NPAR=5                 # 同时运行的样本数（内存不够时自动下调）
BBDUK_T=16
BBDUK_MEM="8g"
KMER=27; HDIST=1
MIN_KEEP=0.995
EXTRACT_PAR=4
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
die() { echo "[$(date)] 错误: $*" >&2; exit 1; }
for t in bismark deduplicate_bismark bismark_methylation_extractor bowtie2 samtools flock md5sum; do
    command -v "$t" >/dev/null 2>&1 || die "找不到 $t"
done
if [ -z "$BBDUK" ]; then
    if command -v bbduk.sh >/dev/null 2>&1; then BBDUK=$(command -v bbduk.sh)
    else BBDUK="${CONDA_PREFIX%/envs/*}/envs/bbmap/bin/bbduk.sh"; fi
fi
[ -x "$BBDUK" ] || die "找不到 bbduk.sh（$BBDUK）。请先安装: conda create -y -n bbmap -c conda-forge -c bioconda bbmap"
BBDIR=$(dirname "$BBDUK")
PATH="${BBDIR}:$PATH" java -version >/dev/null 2>&1 || die "bbduk 需要 java，在 $BBDIR 和 PATH 中都没找到"
MAN="${PREP_DIR}/refs_manifest.tsv"
[ -s "$MAN" ] || die "找不到 $MAN（先运行第 3a 步）"

mkdir -p "$OUTROOT" || die "无法创建 $OUTROOT"
LOG="${OUTROOT}/step3c.log"
exec > >(tee -a "$LOG") 2>&1

NCPU=$(nproc); [ "$THREADS" -gt "$NCPU" ] && THREADS=$NCPU
echo "[$(date)] step3c_mito_own_align.sh 开始。核数 $NCPU，总线程 $THREADS，bbduk: $BBDUK"

exec 9> "${OUTROOT}/.step3c.lock"
flock -n 9 || die "已有 step3c_mito_own_align.sh 在运行（${OUTROOT}/.step3c.lock 被占用）"
OLDP=""
for p in $(pgrep -u "$(id -u)" -f 'bismark|bowtie2|bbduk' 2>/dev/null); do
    [ "$p" = "$$" ] && continue
    case "$(readlink "/proc/$p/cwd" 2>/dev/null)" in "$OUTROOT"*) OLDP="$OLDP $p" ;; esac
done
[ -n "$OLDP" ] && die "$OUTROOT 下还有旧任务的进程:$OLDP，请先 kill 后再运行"

man_get() {   # $1 = 样本，$2 = 列名
    awk -F'\t' -v s="$1" -v c="$2" 'NR==1{for(i=1;i<=NF;i++) h[$i]=i; next} $1==s{print $h[c]; f=1} END{exit !f}' "$MAN"
}
mito_fa() { ls "$1"/*.fa "$1"/*.fasta "$1"/*.fna 2>/dev/null; }
# 参考检查：线粒体索引目录只有 1 条序列，名字与 md5 与 manifest 一致；合并索引已建好且含该序列
check_ref() {   # $1 = 样本
    local S=$1 M C fa cfa n chr md5 d
    M="${REFROOT}/${S}/mito"; C="${REFROOT}/${S}/comb"
    fa=$(mito_fa "$M"); n=$(echo "$fa" | grep -c .)
    [ "$n" -eq 1 ] || die "$M 中应只有 1 个 fasta，现有 $n 个"
    [ "$(grep -c '>' "$fa")" -eq 1 ] || die "$fa 应只有 1 条序列"
    chr=$(grep -m1 '>' "$fa" | tr -d '\r' | sed 's/^>//; s/[[:space:]].*//')
    [ "$chr" = "$(man_get "$S" seqid)" ] || die "$fa 序列名 $chr 与 manifest 不符"
    md5=$(grep -v '>' "$fa" | tr -d '\r\n' | tr 'a-z' 'A-Z' | md5sum | cut -d' ' -f1)
    [ "$md5" = "$(man_get "$S" md5)" ] || die "$fa 序列 md5=$md5 与 manifest 不符"
    for d in CT_conversion GA_conversion; do
        ls "$M/Bisulfite_Genome/${d}/"BS_*.rev.2.bt2* >/dev/null 2>&1 || die "线粒体索引不完整: $M"
        ls "$C/Bisulfite_Genome/${d}/"BS_*.rev.2.bt2* >/dev/null 2>&1 || die "合并参考索引不完整: $C"
    done
    [ -f "$M/index.done" ] && [ -f "$C/index.done" ] || die "$S 的索引没有 index.done（第 3b 步未完成）"
    cfa=$(ls "$C"/*.fa 2>/dev/null | head -n1)
    grep -q -m1 "^>${chr}\([[:space:]]\|$\)" "$cfa" || die "合并参考 $cfa 中没有 $chr"
    [ "$(grep -c "^>${chr}\([[:space:]]\|$\)" "$cfa")" -eq 1 ] || die "合并参考 $cfa 中 $chr 不止一条"
    echo "$chr"
}
for S in $SAMPLES; do
    CHR=$(check_ref "$S") || exit 1
    echo "$S → $CHR（$(man_get "$S" length) bp）"
done

AVAIL_GB=$(awk '/MemAvailable/{printf "%d", $2/1048576}' /proc/meminfo)
MAXPAR=$(( (AVAIL_GB - 40) / (NINST * 16 + 8) )); [ "$MAXPAR" -lt 1 ] && MAXPAR=1
[ "$NPAR" -gt "$MAXPAR" ] && { echo "可用内存 ${AVAIL_GB} GB 只够同时跑 $MAXPAR 个样本，已从 $NPAR 下调"; NPAR=$MAXPAR; }
BT2_P=$(( THREADS / (NPAR * NINST) )); [ "$BT2_P" -lt 1 ] && BT2_P=1
echo "同时运行 $NPAR 个样本；每个 Bismark ${NINST} 个 bowtie2 实例 × $BT2_P 线程；每个 bbduk $BBDUK_T 线程"

# 预筛 k-mer 参考：5 条组装线粒体各做 C→T 和 G→A 转换
KREF="${OUTROOT}/mito_bisulfite_kmer_ref.fa"
mkref() {   # $1 = fasta, $2 = 名字前缀
    local seq
    seq=$(grep -v '>' "$1" | tr -d '\r\n' | tr 'a-z' 'A-Z')
    printf ">%s_CT\n%s\n>%s_GA\n%s\n" "$2" "$(echo "$seq" | tr C T)" "$2" "$(echo "$seq" | tr G A)"
}
NK=0
{ for S in $SAMPLES; do mkref "$(mito_fa "${REFROOT}/${S}/mito")" "$S"; done; } > "${KREF}.tmp" \
    && mv "${KREF}.tmp" "$KREF" || die "写 $KREF 失败"
NK=$(echo $SAMPLES | wc -w)
[ "$(grep -c '>' "$KREF")" -eq $(( NK * 2 )) ] || die "$KREF 应有 $(( NK * 2 )) 条序列"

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

# 验证预筛：抽样 reads 不预筛 / 预筛后各比对本样本线粒体，比较唯一比对数
validate() {   # $1 = 样本, $2 = 线粒体索引目录；在 ${W}/validate 下进行
    local S=$1 G=$2 V="${W}/validate" P1 P2 ref_u new_u ratio
    if [ -f "${V}/validate.done" ]; then echo "  预筛验证已通过，跳过"; return 0; fi
    P1="${PILOT}/${S}/${S}_sub_1.fq.gz"; P2="${PILOT}/${S}/${S}_sub_2.fq.gz"
    [ -s "$P1" ] && [ -s "$P2" ] || { echo "  找不到第 1 步的抽样 reads: $P1"; return 1; }
    mkdir -p "$V"; cd "$V" || return 1
    rm -f validation.tsv
    run_bismark "${S}_sub_nopf" "$G" "$P1" "$P2" || { echo "  未预筛抽样 reads 比对失败"; return 1; }
    prefilter "$P1" "$P2" "${V}/${S}_subpf" || return 1
    run_bismark "${S}_sub_pf" "$G" "${S}_subpf_1.fq.gz" "${S}_subpf_2.fq.gz" || { echo "  预筛后抽样 reads 比对失败"; return 1; }
    ref_u=$(uniq_pairs "${S}_sub_nopf_PE_report.txt"); new_u=$(uniq_pairs "${S}_sub_pf_PE_report.txt")
    ratio=$(awk -v a="$new_u" -v b="$ref_u" 'BEGIN{ printf "%.4f", (b>0 ? a/b : 0) }')
    printf "%s\t%s\t%s\t%s\t%s\n" "$S" "$(man_get "$S" seqid)" "$ref_u" "$new_u" "$ratio" > validation.tsv
    echo "  验证: 未预筛 $ref_u 对，预筛后 $new_u 对，比例 $ratio"
    awk -v r="$ratio" -v m="$MIN_KEEP" 'BEGIN{ exit !(r >= m) }' \
        || { echo "  比例低于 $MIN_KEEP，预筛丢失过多，请把 KMER 改小（如 23）或 HDIST 改为 2 后重跑"; return 1; }
    touch validate.done
    cd "$W" || return 1
}

# ---------------------- 4. 单个样本的完整流程 ------------------------
process_sample() {
    local S=$1 SUB MDICT CDICT CHR LEN R1 R2 A CN C NTOT NPF AU CM AD CD SA SC WF row cx
    if echo " $GAOLIGONG " | grep -q " $S "; then SUB="Gaoligong"; else SUB="Bhutan"; fi
    MDICT="${REFROOT}/${S}/mito"; CDICT="${REFROOT}/${S}/comb"
    CHR=$(man_get "$S" seqid); LEN=$(man_get "$S" length)
    echo "[$(date)] ===== $S 开始：$SUB，参考 $CHR（$LEN bp）====="
    W="${OUTROOT}/${S}"; mkdir -p "$W"; cd "$W" || return 1
    R1="${RAWROOT}/${S}/${S}_1.clean.fq.gz"; R2="${RAWROOT}/${S}/${S}_2.clean.fq.gz"
    [ -s "$R1" ] && [ -s "$R2" ] || { echo "找不到 $R1 或 $R2"; return 1; }

    validate "$S" "$MDICT" || { echo "$S 预筛验证未通过"; return 1; }

    prefilter "$R1" "$R2" "${W}/${S}_pf" || return 1
    read -r NTOT NPF < "${S}_pf.done"
    echo "  全量 $NTOT 对，预筛保留 $NPF 对"

    A="${S}_A_mito"
    run_bismark "$A" "$MDICT" "${S}_pf_1.fq.gz" "${S}_pf_2.fq.gz" || { echo "A 比对失败，见 ${W}/${A}.bismark.log"; return 1; }
    [ "$(first_sq "${A}_pe.bam")" = "$CHR" ] || { echo "${A}_pe.bam 的序列名不是 $CHR"; return 1; }
    AU=$(uniq_pairs "${A}_PE_report.txt")

    CN="${S}_C_nucmito"; C="${S}_C_mito"
    if [ ! -s "${C}_pe.bam" ]; then
        run_bismark "$CN" "$CDICT" "${S}_pf_1.fq.gz" "${S}_pf_2.fq.gz" || { echo "C 比对失败，见 ${W}/${CN}.bismark.log"; return 1; }
        samtools view -h "${CN}_pe.bam" \
          | awk -v c="$CHR" -F'\t' '/^@/ { if ($1=="@SQ" && $2!="SN:"c) next; print; next } $3==c' \
          | samtools view -b -@ 4 -o "${C}_pe.bam.tmp" - \
          && mv "${C}_pe.bam.tmp" "${C}_pe.bam" || { echo "C 过滤失败"; rm -f "${C}_pe.bam.tmp"; return 1; }
        rm -f "${CN}_pe.bam"
    fi
    [ "$(first_sq "${C}_pe.bam")" = "$CHR" ] || { echo "${C}_pe.bam 的序列名不是 $CHR"; return 1; }
    CM=$(npairs_bam "${C}_pe.bam")
    [ "$CM" -gt 0 ] || { echo "C 中没有线粒体 read 对"; return 1; }

    dedup_extract "$A" "$MDICT" || return 1
    dedup_extract "$C" "$MDICT" || return 1

    WF="${OUTROOT}/windows/${S}.tsv"
    [ -s "$WF" ] || window_ret "$S" "$CHR" "${A}.deduplicated.bam" "${C}.deduplicated.bam" "$WF" \
        || { echo "窗口统计失败"; return 1; }

    AD=$(npairs_bam "${A}.deduplicated.bam"); CD=$(npairs_bam "${C}.deduplicated.bam")
    SA="${A}.deduplicated_splitting_report.txt"; SC="${C}.deduplicated_splitting_report.txt"
    row=$(awk -v s="$S" -v sb="$SUB" -v r="$CHR" -v L="$LEN" -v nt="$NTOT" -v np="$NPF" -v au="$AU" -v ad="$AD" -v cm="$CM" -v cd="$CD" 'BEGIN{
        printf "%s\t%s\t%s\t%d\t%d\t%d\t%.3f\t%d\t%d\t%.1f\t%d\t%.1f\t%d", s, sb, r, L, nt, np, 100*np/nt, au, ad, 100*(1-ad/au), cm, 100*cm/au, cd }')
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
    echo "[$(date)] 启动 $S（日志 ${OUTROOT}/${S}/${S}.step3c.log）"
    ( process_sample "$S" ) >> "${OUTROOT}/${S}/${S}.step3c.log" 2>&1 &
    PIDS="$PIDS $!"
    sleep 5
done
# 只等样本任务本身（不带参数的 wait 会连日志的 tee 一起等，主脚本会卡住）
for p in $PIDS; do wait "$p"; done
echo "[$(date)] 所有样本任务已结束，开始汇总"

# ---------------------- 6. 汇总 --------------------------------------
SUMMARY="${OUTROOT}/step3c_summary.tsv"
echo -e "sample\tsubspecies\tmito_ref\tref_length\tpairs_total\tpairs_prefiltered\tprefiltered_pct\tA_unique\tA_dedup_pairs\tA_dup_pct\tC_mito_pairs\tC_retained_pct\tC_dedup_pairs\tA_CpG\tC_CpG\tC_CHG\tC_CHH\tC_CpG_calls\tC_CHH_calls\twin_median\twin_lt0.9\twin_n" > "$SUMMARY"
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
[ -n "$FAILED" ] && echo "未完成样本:$FAILED（见 ${OUTROOT}/<样本>/<样本>.step3c.log）"
echo "请发送: $SUMMARY、$VAL、$ALLW"
