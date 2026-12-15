#!/bin/bash
# ====================================================================
# 第 2a 步：建高黎贡一致序列参考，并用预实验抽样 reads 验证
#
# 1. 用 Gaoligong_mito_consensus_SNV.fa 建两个 Bismark 索引：
#      G_MITO_DICT  只含高黎贡线粒体一致序列（比对 A2 和甲基化提取用）
#      G_COMB_DIR   核基因组 + 高黎贡线粒体一致序列（比对 C2 用）
# 2. 对高黎贡样本的 2000 万对抽样 reads（第 1 步已抽好，直接复用）做两种比对：
#      A2  只比对高黎贡一致序列
#      C2  比对"核基因组 + 高黎贡一致序列"
#    与第 1 步用 PQ740950.1 得到的 A、C 对比：保留率应从约 60% 升到接近不丹样本的 80%–84%。
# 3. 按 100 bp 窗口统计保留率（C 去重后深度 / A 去重后深度）：
#    高黎贡样本新参考、高黎贡样本旧参考、不丹样本旧参考各算一遍，只用已有 BAM，不重新比对不丹样本。
#
# 运行：
#   cd ${WORK_ROOT}/PBS
#   nohup bash step2a_gaoligong_ref_check.sh > step2a.nohup.out 2>&1 &
# 结果：${OUTROOT}/step2a_summary.tsv 和 ${OUTROOT}/window_retention_all.tsv —— 请发给我
# 中断后重新运行会跳过已完成的步骤。
# 版本：v1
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
G_FA_SRC="${GENOME_ROOT}/Takin_Hu_genomic_Methylation/Gaoligong_mito_consensus_SNV.fa"   # 把下载的一致序列放到这里
NUC_FA="${GENOME_ROOT}/Takin_Hu_genomic/Takin_chr_genome.fasta"        # 核基因组（只读）
G_MITO_DICT="${GENOME_ROOT}/Takin_Hu_genomic_Methylation/Takin_Mito_Gaoligong_Methylation_dict"   # 新建
G_COMB_DIR="${GENOME_ROOT}/Takin_Genome_Mito_Gaoligong_Methylation_dict"                          # 新建
PILOT="${WORK_ROOT}/Mito_pilot"                      # 第 1 步结果（只读）
OUTROOT="${WORK_ROOT}/Mito_pilot_Gaoligong_ref"

SAMPLES="DZD02"                 # 重新比对的高黎贡样本；时间允许可改为 "DZD02 DZD_P HWQ_5"
OLDREF_SAMPLES="DZD02 DZD_P HWQ_5 XZ_LN YX_LN"   # 用第 1 步已有 BAM 计算旧参考的窗口保留率
G_CHR="Gaoligong_mito_consensus"
G_SEQ_MD5="3a85c9b63b259e1d29d61feec55ecea8"     # 一致序列（大写、去换行）的 md5
THREADS=90
MULTICORE=4
EXTRACT_PAR=8
WIN=100                         # 窗口大小（bp）
EDGE_WIN=3                      # 两端各排除几个窗口（参考两端的比对不完整）
LIBOPT=""; NINST=2              # 定向建库（第 1 步已确定）

# ---------------------- 2. 环境与检查 --------------------------------
if [ "${CONDA_DEFAULT_ENV:-}" != "$CONDA_ENV" ]; then
    CONDA_BASE="$(conda info --base 2>/dev/null)"
    [ -f "$CONDA_BASE/etc/profile.d/conda.sh" ] || { echo "找不到 conda"; exit 1; }
    source "$CONDA_BASE/etc/profile.d/conda.sh"
    conda activate "$CONDA_ENV" || { echo "无法激活 $CONDA_ENV"; exit 1; }
fi
set -uo pipefail
die() { echo "[$(date)] 错误: $*"; exit 1; }
for t in bismark bismark_genome_preparation deduplicate_bismark bismark_methylation_extractor bowtie2 samtools flock; do
    command -v "$t" >/dev/null 2>&1 || die "找不到 $t"
done
mkdir -p "$OUTROOT" || die "无法创建 $OUTROOT"
LOG="${OUTROOT}/step2a.log"
exec > >(tee -a "$LOG") 2>&1

NCPU=$(nproc); [ "$THREADS" -gt "$NCPU" ] && THREADS=$NCPU
echo "[$(date)] step2a_gaoligong_ref_check.sh v1 开始。核数 $NCPU，总线程 $THREADS"

exec 9> "${OUTROOT}/.step2a.lock"
flock -n 9 || die "已有 step2a_gaoligong_ref_check.sh 在运行（${OUTROOT}/.step2a.lock 被占用）"
OLDP=""
for p in $(pgrep -u "$(id -u)" -f 'bismark|bowtie2' 2>/dev/null); do
    [ "$p" = "$$" ] && continue
    case "$(readlink "/proc/$p/cwd" 2>/dev/null)" in "$OUTROOT"*) OLDP="$OLDP $p" ;; esac
done
[ -n "$OLDP" ] && die "$OUTROOT 下还有旧任务的进程:$OLDP，请先 kill 后再运行"

# 一致序列检查：1 条序列、名字为 G_CHR、序列 md5 正确
[ -s "$G_FA_SRC" ] || die "找不到 $G_FA_SRC（请把 Gaoligong_mito_consensus_SNV.fa 放到这里）"
[ -s "$NUC_FA" ]   || die "找不到核基因组 $NUC_FA"
[ "$(grep -c '>' "$G_FA_SRC")" -eq 1 ] || die "$G_FA_SRC 应只有 1 条序列"
HDR=$(grep -m1 '>' "$G_FA_SRC" | tr -d '\r' | sed 's/^>//; s/[[:space:]].*//')
[ "$HDR" = "$G_CHR" ] || die "序列名是 $HDR，应为 $G_CHR"
MD5=$(grep -v '>' "$G_FA_SRC" | tr -d '\r\n' | tr 'a-z' 'A-Z' | md5sum | cut -d' ' -f1)
[ "$MD5" = "$G_SEQ_MD5" ] || die "一致序列 md5=$MD5，应为 $G_SEQ_MD5，文件可能不完整"
LEN=$(grep -v '>' "$G_FA_SRC" | tr -d '\r\n' | wc -c)
echo "高黎贡一致序列: $G_CHR  ${LEN} bp  md5 正确"

# 内存限制并行份数（合并参考的 bowtie2 实例每个约 15 GB）
MC=$MULTICORE
AVAIL_GB=$(awk '/MemAvailable/{printf "%d", $2/1048576}' /proc/meminfo)
MAXMC=$(( (AVAIL_GB - 20) / (NINST * 16) )); [ "$MAXMC" -lt 1 ] && MAXMC=1
[ "$MC" -gt "$MAXMC" ] && { echo "可用内存 ${AVAIL_GB} GB 只够 --multicore $MAXMC，已从 $MC 下调"; MC=$MAXMC; }
BT2_P=$(( (THREADS - MC) / (MC * NINST) )); [ "$BT2_P" -lt 1 ] && BT2_P=1
echo "Bismark --multicore $MC，每份 $NINST 个 bowtie2 实例 × $BT2_P 线程"

# ---------------------- 3. 建索引（各只建一次） ----------------------
no_other_fasta() {   # $1 = 目录, $2 = 允许存在的 fasta
    local n
    n=$(ls "$1"/*.fa "$1"/*.fasta "$1"/*.fna "$1"/*.fa.gz "$1"/*.fasta.gz 2>/dev/null | grep -v "^$2$" | wc -l)
    [ "$n" -eq 0 ] || die "$1 中已有其他 fasta，Bismark 会把它们一起建进索引，请先移走"
}
check_index() {
    for d in CT_conversion GA_conversion; do
        ls "$1/Bisulfite_Genome/${d}/"BS_*.rev.2.bt2* >/dev/null 2>&1 || die "索引不完整: $1 $d"
    done
}

# 3.1 只含线粒体一致序列
G_MITO_FA="${G_MITO_DICT}/Gaoligong_mito_consensus.fa"
if [ -f "${G_MITO_DICT}/index.done" ]; then
    echo "[$(date)] 高黎贡线粒体索引已建好，跳过"
else
    mkdir -p "$G_MITO_DICT" || die "无法创建 $G_MITO_DICT"
    no_other_fasta "$G_MITO_DICT" "$G_MITO_FA"
    tr -d '\r' < "$G_FA_SRC" | awk 'NF > 0' > "$G_MITO_FA" || die "写 $G_MITO_FA 失败"
    rm -rf "${G_MITO_DICT}/Bisulfite_Genome"
    echo "[$(date)] 建高黎贡线粒体 Bismark 索引（几分钟）"
    bismark_genome_preparation --bowtie2 "$G_MITO_DICT" > "${G_MITO_DICT}/genome_preparation.log" 2>&1 \
        || die "建索引失败，见 ${G_MITO_DICT}/genome_preparation.log"
    check_index "$G_MITO_DICT"
    date '+%F %T' > "${G_MITO_DICT}/index.done"
fi

# 3.2 核基因组 + 线粒体一致序列
G_COMB_FA="${G_COMB_DIR}/Takin_chr_genome_plus_Gaoligong_mito.fa"
if [ -f "${G_COMB_DIR}/index.done" ]; then
    echo "[$(date)] 高黎贡合并参考索引已建好，跳过（$(cat "${G_COMB_DIR}/index.done")）"
else
    mkdir -p "$G_COMB_DIR" || die "无法创建 $G_COMB_DIR"
    no_other_fasta "$G_COMB_DIR" "$G_COMB_FA"
    FREE_GB=$(df -P -BG "$G_COMB_DIR" | awk 'NR==2{gsub("G","",$4); print $4}')
    [ "$FREE_GB" -ge 40 ] || die "$G_COMB_DIR 可用空间 ${FREE_GB} GB，不足 40 GB"
    echo "[$(date)] 检查核基因组"
    awk '/^>/{if (n) print n"\t"l; n=substr($1,2); l=0; next} {gsub(/\r/,""); l+=length($0)} END{print n"\t"l}' "$NUC_FA" \
        > "${G_COMB_DIR}/nuclear_seq_lengths.tsv" || die "读取核基因组失败"
    NNUC=$(wc -l < "${G_COMB_DIR}/nuclear_seq_lengths.tsv")
    awk -F'\t' -v c="$G_CHR" '$1==c{f=1} END{exit !f}' "${G_COMB_DIR}/nuclear_seq_lengths.tsv" && die "核基因组中已有同名序列 $G_CHR"
    echo "[$(date)] 写合并 fasta（核 $NNUC 条 + $G_CHR）"
    { tr -d '\r' < "$NUC_FA"; echo; tr -d '\r' < "$G_FA_SRC"; echo; } | awk 'NF > 0' > "${G_COMB_FA}.tmp" || die "写合并 fasta 失败"
    [ "$(grep -c '>' "${G_COMB_FA}.tmp")" -eq $((NNUC + 1)) ] || die "合并 fasta 序列数不对"
    mv "${G_COMB_FA}.tmp" "$G_COMB_FA"
    rm -rf "${G_COMB_DIR}/Bisulfite_Genome"
    echo "[$(date)] 建高黎贡合并参考 Bismark 索引（约 1–3 小时）"
    bismark_genome_preparation --bowtie2 --parallel $(( THREADS / 2 )) "$G_COMB_DIR" \
        > "${G_COMB_DIR}/genome_preparation.log" 2>&1 || die "建索引失败，见 ${G_COMB_DIR}/genome_preparation.log"
    check_index "$G_COMB_DIR"
    echo "$(date '+%F %T')  核 ${NNUC} 条 + ${G_CHR}" > "${G_COMB_DIR}/index.done"
    echo "[$(date)] 高黎贡合并参考索引完成"
fi

# ---------------------- 4. 工具函数 ----------------------------------
uniq_pairs() { grep -m1 "Number of paired-end alignments with a unique best hit" "$1" | awk -F'\t' '{print $2}'; }
meth_n()   { grep -m1 "Total methylated C's in $2 context" "$1" | awk -F'\t' '{print $2}'; }
unmeth_n() { grep -m1 -E "Total (C to T conversions|unmethylated C's) in $2 context" "$1" | awk -F'\t' '{print $2}'; }
pct() { awk -v m="$1" -v u="$2" 'BEGIN{ if (m+u>0) printf "%.3f", 100*m/(m+u); else print "NA" }'; }
first_sq() { samtools view -H "$1" | awk '$1=="@SQ"{sub("SN:","",$2); print $2; exit}'; }

run_bismark() {   # $1 = 输出名, $2 = 参考目录；在单独子目录中运行（不用 --basename），完成后改名移出
    local B=$1 G=$2
    if [ -s "${B}_pe.bam" ] && [ -n "$(uniq_pairs "${B}_PE_report.txt" 2>/dev/null)" ]; then
        echo "  $B 已完成，跳过"; return 0
    fi
    echo "[$(date)]   比对 $B"
    local D="${W}/${B}.bismark_run" nb nr
    rm -rf "$D"; mkdir -p "$D/tmp"
    rm -f "${B}_pe.bam" "${B}_PE_report.txt"
    bismark --genome "$G" $LIBOPT --multicore "$MC" -p "$BT2_P" -o "$D" --temp_dir "$D/tmp" \
        -1 "$R1" -2 "$R2" > "${B}.bismark.log" 2>&1 || return 1
    nb=$(find "$D" -maxdepth 1 -name '*_pe.bam' | wc -l)
    nr=$(find "$D" -maxdepth 1 -name '*_PE_report.txt' | wc -l)
    [ "$nb" -eq 1 ] && [ "$nr" -eq 1 ] || { echo "  $B: $D 中有 $nb 个 BAM、$nr 个报告（应各为 1）"; return 1; }
    mv "$D"/*_pe.bam "${B}_pe.bam" && mv "$D"/*_PE_report.txt "${B}_PE_report.txt" || return 1
    samtools quickcheck "${B}_pe.bam" || { echo "  ${B}_pe.bam 不完整"; return 1; }
    [ -n "$(uniq_pairs "${B}_PE_report.txt")" ] || { echo "  ${B}_PE_report.txt 中读不到唯一比对数"; return 1; }
    rm -rf "$D"
}

# 窗口保留率：$1 = 样本, $2 = 参考标签, $3 = A 去重 BAM, $4 = C 去重 BAM（只含线粒体）, $5 = 输出
window_ret() {
    local S=$1 REF=$2 A=$3 C=$4 OUT=$5 CHR TMP
    CHR=$(first_sq "$A")
    [ "$(first_sq "$C")" = "$CHR" ] || { echo "  $A 与 $C 的线粒体序列名不同"; return 1; }
    TMP="${OUT}.work"; mkdir -p "$TMP"
    samtools sort -@ 8 -o "$TMP/A.bam" "$A" && samtools index "$TMP/A.bam" || return 1
    samtools sort -@ 8 -o "$TMP/C.bam" "$C" && samtools index "$TMP/C.bam" || return 1
    samtools depth -a -r "$CHR" "$TMP/A.bam" "$TMP/C.bam" \
      | awk -v w="$WIN" -v s="$S" -v r="$REF" 'BEGIN{OFS="\t"}
            { b=int(($2-1)/w); a[b]+=$3; c[b]+=$4; n[b]++; if (b>mx) mx=b }
            END{ for (i=0; i<=mx; i++) { ma=a[i]/n[i]; mc=c[i]/n[i]
                     printf "%s\t%s\t%d\t%d\t%.1f\t%.1f\t%s\n", s, r, i*w, i*w+n[i], ma, mc, (ma>0 ? sprintf("%.3f", mc/ma) : "NA") } }' \
      > "${OUT}.tmp" || return 1
    [ -s "${OUT}.tmp" ] || return 1
    mv "${OUT}.tmp" "$OUT"; rm -rf "$TMP"
}
win_stats() {   # $1 = 窗口文件 → 中位保留率、<0.9 的窗口数、窗口数（排除两端各 EDGE_WIN 个窗口）
    # 不用 gawk 专有的 asort（Ubuntu 默认 awk 是 mawk），先排序再取中位数
    awk -F'\t' -v e="$EDGE_WIN" '{ r[NR]=$7 } END{ for (i=e+1; i<=NR-e; i++) if (r[i]!="NA") print r[i] }' "$1" \
      | sort -g \
      | awk '{ v[NR]=$1; if ($1+0 < 0.9) k++ }
             END{ if (NR==0) { printf "NA\t0\t0"; exit }
                  med=(NR%2 ? v[(NR+1)/2] : (v[NR/2]+v[NR/2+1])/2)
                  printf "%.3f\t%d\t%d", med, k+0, NR }'
}

# ---------------------- 5. 高黎贡样本：新参考比对 --------------------
SUMMARY="${OUTROOT}/step2a_summary.tsv"
echo -e "sample\tpairs\tA_old_unique\tA2_unique\tA2_vs_A_old_pct\tC_old_mito_pairs\tC2_mito_pairs\tC_old_retained_pct\tC2_retained_pct\tC_old_CpG\tC2_CpG\tC2_CHG\tC2_CHH\tC2_CpG_calls\twin_median_old\twin_lt0.9_old\twin_median_new\twin_lt0.9_new\twin_n" > "$SUMMARY"
FAILED=""
WINDIR="${OUTROOT}/windows"; mkdir -p "$WINDIR"

for S in $SAMPLES; do
    echo; echo "[$(date)] ===== $S（高黎贡一致序列）====="
    W="${OUTROOT}/${S}"; mkdir -p "$W"; cd "$W" || continue
    P="${PILOT}/${S}"
    R1="${P}/${S}_sub_1.fq.gz"; R2="${P}/${S}_sub_2.fq.gz"
    [ -f "${P}/sub.done" ] && [ -s "$R1" ] && [ -s "$R2" ] || { echo "第 1 步的抽样 reads 不完整: $P"; FAILED="$FAILED $S"; continue; }
    NP=$(cat "${P}/sub.done")

    run_bismark "${S}_A2_gmito"   "$G_MITO_DICT" || { echo "A2 比对失败，见 ${W}/${S}_A2_gmito.bismark.log"; FAILED="$FAILED $S"; continue; }
    if [ -s "${S}_C2_mito_pe.bam" ] && [ -n "$(uniq_pairs "${S}_C2_nucgmito_PE_report.txt" 2>/dev/null)" ]; then
        echo "  ${S}_C2_nucgmito 已完成（线粒体部分已过滤出），跳过"
    else
        run_bismark "${S}_C2_nucgmito" "$G_COMB_DIR" || { echo "C2 比对失败，见 ${W}/${S}_C2_nucgmito.bismark.log"; FAILED="$FAILED $S"; continue; }
    fi

    # C2 中只保留比对到高黎贡线粒体的 read 对
    if [ ! -s "${S}_C2_mito_pe.bam" ]; then
        samtools view -h "${S}_C2_nucgmito_pe.bam" \
          | awk -v c="$G_CHR" -F'\t' '/^@/ { if ($1=="@SQ" && $2!="SN:"c) next; print; next } $3==c' \
          | samtools view -b -@ 4 -o "${S}_C2_mito_pe.bam.tmp" - \
          && mv "${S}_C2_mito_pe.bam.tmp" "${S}_C2_mito_pe.bam" || { echo "C2 过滤失败"; rm -f "${S}_C2_mito_pe.bam.tmp"; FAILED="$FAILED $S"; continue; }
    fi

    # 去重 + 提取（提取用只含一致序列的索引目录，序列名一致）
    for B in "${S}_A2_gmito" "${S}_C2_mito"; do
        [ -s "${B}.deduplicated.bam" ] || deduplicate_bismark -p --bam -o "$B" "${B}_pe.bam" > "${B}.dedup.log" 2>&1 \
            || { echo "$B 去重失败"; continue; }
        [ -s "${B}.deduplicated_splitting_report.txt" ] || \
            bismark_methylation_extractor -p --no_overlap --comprehensive --gzip --CX --cytosine_report \
                --genome_folder "$G_MITO_DICT" --parallel "$EXTRACT_PAR" -o . "${B}.deduplicated.bam" \
                > "${B}.extract.log" 2>&1 || echo "$B 提取失败"
    done
    SC="${S}_C2_mito.deduplicated_splitting_report.txt"
    [ -s "$SC" ] || { echo "缺少 $SC"; FAILED="$FAILED $S"; continue; }
    for cx in CpG CHG CHH; do
        [ -n "$(meth_n "$SC" $cx)" ] && [ -n "$(unmeth_n "$SC" $cx)" ] || { echo "无法从 $SC 读出 $cx 计数"; FAILED="$FAILED $S"; continue 2; }
    done

    # 新参考的窗口保留率
    WN="${WINDIR}/${S}_Gaoligong_consensus.tsv"
    [ -s "$WN" ] || window_ret "$S" "Gaoligong_consensus" "${S}_A2_gmito.deduplicated.bam" "${S}_C2_mito.deduplicated.bam" "$WN" \
        || { echo "窗口统计失败（新参考）"; FAILED="$FAILED $S"; continue; }
    # 旧参考的窗口保留率（第 1 步的 BAM）
    WO="${WINDIR}/${S}_PQ740950.tsv"
    [ -s "$WO" ] || window_ret "$S" "PQ740950" "${P}/${S}_A_mito.deduplicated.bam" "${P}/${S}_C_mito.deduplicated.bam" "$WO" \
        || { echo "窗口统计失败（旧参考）"; FAILED="$FAILED $S"; continue; }

    AO=$(uniq_pairs "${P}/${S}_A_mito_PE_report.txt"); A2=$(uniq_pairs "${S}_A2_gmito_PE_report.txt")
    CO=$(( $(samtools view -c -@ 4 "${P}/${S}_C_mito_pe.bam") / 2 ))
    C2=$(( $(samtools view -c -@ 4 "${S}_C2_mito_pe.bam") / 2 ))
    SO="${P}/${S}_C_mito.deduplicated_splitting_report.txt"
    COLD=$(pct "$(meth_n "$SO" CpG)" "$(unmeth_n "$SO" CpG)")
    CPG_CALLS=$(( $(meth_n "$SC" CpG) + $(unmeth_n "$SC" CpG) ))
    row=$(awk -v s="$S" -v np="$NP" -v ao="$AO" -v a2="$A2" -v co="$CO" -v c2="$C2" 'BEGIN{
        printf "%s\t%d\t%d\t%d\t%.1f\t%d\t%d\t%.1f\t%.1f", s, np, ao, a2, 100*a2/ao, co, c2, 100*co/ao, 100*c2/a2 }')
    row="${row}\t${COLD}\t$(pct "$(meth_n "$SC" CpG)" "$(unmeth_n "$SC" CpG)")\t$(pct "$(meth_n "$SC" CHG)" "$(unmeth_n "$SC" CHG)")\t$(pct "$(meth_n "$SC" CHH)" "$(unmeth_n "$SC" CHH)")\t${CPG_CALLS}"
    WSO=$(win_stats "$WO"); WSN=$(win_stats "$WN")
    row="${row}\t$(echo "$WSO" | cut -f1,2)\t${WSN}"
    echo -e "$row" >> "$SUMMARY"
    echo -e "$row"
    rm -f "${S}_C2_nucgmito_pe.bam"     # 合并参考的全量 BAM 较大，已过滤出线粒体部分后删除
done

# ---------------------- 6. 旧参考窗口保留率（不重新比对） -----------
echo; echo "[$(date)] 旧参考（PQ740950.1）窗口保留率"
for S in $OLDREF_SAMPLES; do
    P="${PILOT}/${S}"; WO="${WINDIR}/${S}_PQ740950.tsv"
    [ -s "$WO" ] && continue
    [ -s "${P}/${S}_A_mito.deduplicated.bam" ] && [ -s "${P}/${S}_C_mito.deduplicated.bam" ] || { echo "  $S: 缺少第 1 步的去重 BAM，跳过"; continue; }
    mkdir -p "${OUTROOT}/${S}"; cd "${OUTROOT}/${S}" || continue
    window_ret "$S" "PQ740950" "${P}/${S}_A_mito.deduplicated.bam" "${P}/${S}_C_mito.deduplicated.bam" "$WO" \
        || echo "  $S: 窗口统计失败"
done
ALLW="${OUTROOT}/window_retention_all.tsv"
{ echo -e "sample\treference\tstart0\tend\tmean_depth_A\tmean_depth_C\tretained"; cat "$WINDIR"/*.tsv; } > "$ALLW"
echo "窗口统计（中位保留率 / <0.9 的窗口数 / 窗口数，排除两端各 $EDGE_WIN 个）:"
for f in "$WINDIR"/*.tsv; do echo -e "  $(basename "$f" .tsv)\t$(win_stats "$f")"; done

echo; echo "[$(date)] 完成"
column -t "$SUMMARY"
[ -n "$FAILED" ] && echo "未完成样本:$FAILED（详见 $LOG 和各样本目录下的 *.log）"
echo "请发送: $SUMMARY 和 $ALLW"
