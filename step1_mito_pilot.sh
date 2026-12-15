#!/bin/bash
# ====================================================================
# 第 1 步（预实验）：判断现有线粒体 CpG 信号是否来自 NUMT，确定正式比对方案
#
# 每个样本抽取 NPAIRS 对 clean reads，做三种比对：
#   A  只比对线粒体参考（与原分析相同的参考，默认打分阈值）
#   B  只比对线粒体参考，放宽打分阈值 --score_min L,0,-0.6（检验参考序列差异造成的比对损失）
#   C  比对"核基因组 + 线粒体"合并参考（NUMT 来源的 reads 会落到核基因组上）
#      合并参考索引建在 ${GENOME_ROOT}/Takin_Genome_Mito_Methylation_dict，只建一次，正式比对沿用
# A 和 C 中比对到线粒体的 reads 分别去重、提取甲基化，比较两者的 CpG/CHG/CHH 水平。
#
# 另外：从已有 Bismark 报告统计四条链的比对数，自动判断建库方向。
#
# 运行：
#   cd ${WORK_ROOT}/PBS
#   nohup bash step1_mito_pilot.sh > step1_pilot.nohup.out 2>&1 &
# 结果：${OUTROOT}/pilot_summary.tsv 和 ${OUTROOT}/library_strand_check.tsv —— 请发给我
# 中断后重新运行会跳过已完成的步骤。
# 同一时间只能运行一个本脚本：脚本加了文件锁，并会检查 Mito_pilot 下是否还有旧任务的 bismark/bowtie2 进程。
# 版本：v6（Bismark --multicore 不再与 --basename 同用；90 线程；修正甲基化计数解析）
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
RAWROOT="${WORK_ROOT}/WGBS_Data"   # fastp 二次质控后的 <样本>/<样本>_1.clean.fq.gz
EXISTING="${WORK_ROOT}/Mito_Methylation_Result"   # 原分析结果（只读）
MITO_DICT="${GENOME_ROOT}/Takin_Hu_genomic_Methylation/Takin_Mito_Methylation_dict"   # 原分析用的线粒体索引（已建好）
MITO_FA="${MITO_DICT}/Budorcas_taxicolor_whitei.fasta"
NUC_FA="${GENOME_ROOT}/Takin_Hu_genomic/Takin_chr_genome.fasta"     # 核基因组（只读）
COMB_DIR="${GENOME_ROOT}/Takin_Genome_Mito_Methylation_dict"          # 新建：核基因组 + 线粒体合并参考与索引
OUTROOT="${WORK_ROOT}/Mito_pilot"

SAMPLES="DZD02 DZD_P HWQ_5 XZ_LN YX_LN"
NPAIRS=20000000       # 每个样本抽取的 read 对数
LIBRARY="directional" # 已由四链统计确定（互补链 < 0.1%）；auto = 重新根据已有报告判断
THREADS=90            # 总线程上限（bowtie2 线程 + Bismark 主进程）
MULTICORE=4           # Bismark --multicore 并行份数。Bismark 主进程（perl）是单线程的，
                      # 只开 1 份时 perl 跟不上 bowtie2，多开几份才能把 90 线程用满
EXTRACT_PAR=8         # bismark_methylation_extractor --parallel（每份约占 3 个核）
EXPECTED_MD5="d847e82d58a34178294a8c35a6ad0e43"   # PQ740950.1 序列（大写、去换行）的 md5

# ---------------------- 2. 环境与检查 --------------------------------
if [ "${CONDA_DEFAULT_ENV:-}" != "$CONDA_ENV" ]; then
    CONDA_BASE="$(conda info --base 2>/dev/null)"
    [ -f "$CONDA_BASE/etc/profile.d/conda.sh" ] || { echo "找不到 conda"; exit 1; }
    source "$CONDA_BASE/etc/profile.d/conda.sh"
    conda activate "$CONDA_ENV" || { echo "无法激活 $CONDA_ENV"; exit 1; }
fi
set -uo pipefail
die() { echo "[$(date)] 错误: $*"; exit 1; }
for t in bismark bismark_genome_preparation deduplicate_bismark bismark_methylation_extractor bowtie2 samtools; do
    command -v "$t" >/dev/null 2>&1 || die "找不到 $t"
done
mkdir -p "$OUTROOT" || die "无法创建 $OUTROOT"
LOG="${OUTROOT}/step1_pilot.log"
exec > >(tee -a "$LOG") 2>&1

NCPU=$(nproc); [ "$THREADS" -gt "$NCPU" ] && THREADS=$NCPU
MEM_GB=$(awk '/MemTotal/{printf "%d", $2/1048576}' /proc/meminfo)
echo "[$(date)] step1_mito_pilot.sh v6 开始。核数 $NCPU，内存 ${MEM_GB} GB，总线程 $THREADS"

# 防止重复运行：文件锁 + 检查旧任务残留进程
exec 9> "${OUTROOT}/.step1_pilot.lock"
flock -n 9 || die "已有 step1_mito_pilot.sh 或它启动的 bismark/bowtie2 仍在运行（${OUTROOT}/.step1_pilot.lock 被占用），请先停掉"
OLDP=""
for p in $(pgrep -u "$(id -u)" -f 'bismark|bowtie2' 2>/dev/null); do
    [ "$p" = "$$" ] && continue
    case "$(readlink "/proc/$p/cwd" 2>/dev/null)" in "$OUTROOT"*) OLDP="$OLDP $p" ;; esac
done
[ -n "$OLDP" ] && die "Mito_pilot 下还有旧任务的进程:$OLDP，请先 kill 后再运行"

[ -s "$MITO_FA" ] || die "找不到线粒体参考 $MITO_FA"
[ -s "$NUC_FA" ]  || die "找不到核基因组 $NUC_FA"
[ -d "${MITO_DICT}/Bisulfite_Genome" ] || die "线粒体索引不存在: ${MITO_DICT}/Bisulfite_Genome"
MITO_CHR=$(grep -m1 '>' "$MITO_FA" | sed 's/^>//; s/[[:space:]].*//')
NSEQ=$(grep -c '>' "$MITO_FA")
[ "$NSEQ" -eq 1 ] || die "线粒体参考应只有 1 条序列，实际 $NSEQ 条"
MD5=$(grep -v '>' "$MITO_FA" | tr -d '\r\n' | tr 'a-z' 'A-Z' | md5sum | cut -d' ' -f1)
echo "线粒体参考: $MITO_CHR  md5=$MD5"
[ "$MD5" = "$EXPECTED_MD5" ] || echo "注意: 线粒体序列与 NCBI PQ740950.1 不完全一致，请核对（不影响本步运行）"

# ---------------------- 3. 建库方向（统计已有报告） ------------------
STRAND_TSV="${OUTROOT}/library_strand_check.tsv"      # 每个已有报告一行
echo -e "sample\treport\tOT\tOB\tCTOT\tCTOB\ttotal\tcomplementary_pct" > "$STRAND_TSV"
for S in $SAMPLES; do
    for R in "${EXISTING}/${S}/"*_PE_report.txt; do
        [ -s "$R" ] || continue
        awk -F'\t' -v s="$S" -v r="$(basename "$R" _bismark_bt2_PE_report.txt)" '
            /^(CT|GA)\/(CT|GA)\/(CT|GA):/ {
                if ($3 ~ /complementary to \(converted\) top/)         ctot += $2
                else if ($3 ~ /complementary to \(converted\) bottom/) ctob += $2
                else if ($3 ~ /\(converted\) top/)                     ot   += $2
                else if ($3 ~ /\(converted\) bottom/)                  ob   += $2 }
            END { t = ot+ob+ctot+ctob
                  printf "%s\t%s\t%d\t%d\t%d\t%d\t%d\t%s\n", s, r, ot, ob, ctot, ctob, t, (t>0 ? sprintf("%.2f", 100*(ctot+ctob)/t) : "NA") }' "$R" >> "$STRAND_TSV"
    done
done
# 每个样本只取比对数最多的报告判断方向（部分分片的 bowtie2 实例可能中途退出，四条链计数不完整）
echo "各样本比对数最多的报告:"
awk -F'\t' 'NR>1 && $7>best[$1] {best[$1]=$7; line[$1]=$0} END{for (s in line) print line[s]}' "$STRAND_TSV" | sort | column -t
if [ "$LIBRARY" = "auto" ]; then
    COMP=$(awk -F'\t' 'NR>1 && $7>best[$1] {best[$1]=$7; c[$1]=$5+$6} END{for (s in best){a+=c[s]; t+=best[s]} if(t>0) printf "%.2f", 100*a/t; else print "NA"}' "$STRAND_TSV")
    [ "$COMP" = "NA" ] && die "无法从已有报告判断建库方向，请手动设置 LIBRARY"
    if   awk -v c="$COMP" 'BEGIN{exit !(c < 20)}'; then LIBRARY="directional"
    elif awk -v c="$COMP" 'BEGIN{exit !(c > 35)}'; then LIBRARY="non_directional"
    else die "互补链比例 ${COMP}% 介于 20%–35%，无法自动判断，请把 $STRAND_TSV 发给我"; fi
    echo "互补链（CTOT+CTOB）比例 ${COMP}% → LIBRARY=$LIBRARY"
fi
case "$LIBRARY" in
    directional)     LIBOPT="";                   NINST=2 ;;
    non_directional) LIBOPT="--non_directional";  NINST=4 ;;
    *) die "LIBRARY 只能是 auto / directional / non_directional" ;;
esac
# 合并参考的 bowtie2 实例每个约占 15 GB 内存（实测 11–15 GB），按内存限制并行份数
MC=$MULTICORE
AVAIL_GB=$(awk '/MemAvailable/{printf "%d", $2/1048576}' /proc/meminfo)   # 机器上还有其他任务，按可用内存算
MAXMC=$(( (AVAIL_GB - 20) / (NINST * 16) )); [ "$MAXMC" -lt 1 ] && MAXMC=1
[ "$MC" -gt "$MAXMC" ] && { echo "可用内存 ${AVAIL_GB} GB 只够 --multicore $MAXMC，已从 $MC 下调"; MC=$MAXMC; }
# 每份 Bismark 占 1 个核（perl）+ NINST 个 bowtie2 实例
BT2_P=$(( (THREADS - MC) / (MC * NINST) )); [ "$BT2_P" -lt 1 ] && BT2_P=1
echo "Bismark --multicore $MC，每份 $NINST 个 bowtie2 实例 × $BT2_P 线程，共 $(( MC * NINST * BT2_P + MC )) 线程"

# ---------------------- 4. 合并参考索引（只建一次） ------------------
# 目录中只放一个合并 fasta：核基因组全部序列 + 线粒体序列（去掉 Windows 换行符）
COMB_FA="${COMB_DIR}/Takin_chr_genome_plus_mito.fa"
DONE_IDX="${COMB_DIR}/index.done"
if [ -f "$DONE_IDX" ]; then
    echo "[$(date)] 合并参考索引已建好，跳过（$(cat "$DONE_IDX")）"
else
    mkdir -p "$COMB_DIR" || die "无法创建 $COMB_DIR"
    OTHER=$(ls "$COMB_DIR"/*.fa "$COMB_DIR"/*.fasta "$COMB_DIR"/*.fna "$COMB_DIR"/*.fa.gz "$COMB_DIR"/*.fasta.gz 2>/dev/null | grep -v "^${COMB_FA}$" | wc -l)
    [ "$OTHER" -eq 0 ] || die "$COMB_DIR 中已有其他 fasta，Bismark 会把它们一起建进索引，请先移走"
    FREE_GB=$(df -P -BG "$COMB_DIR" | awk 'NR==2{gsub("G","",$4); print $4}')
    echo "合并参考目录可用空间 ${FREE_GB} GB"
    [ "$FREE_GB" -ge 40 ] || die "可用空间不足 40 GB（合并 fasta 约 2.6 GB，Bismark 索引约 15–20 GB）"

    echo "[$(date)] 检查核基因组 $NUC_FA"
    awk '/^>/{if (n) print n"\t"l; n=substr($1,2); l=0; next} {gsub(/\r/,""); l+=length($0)} END{print n"\t"l}' "$NUC_FA" \
        > "${COMB_DIR}/nuclear_seq_lengths.tsv" || die "读取核基因组失败"
    NNUC=$(wc -l < "${COMB_DIR}/nuclear_seq_lengths.tsv")
    TNUC=$(awk -F'\t' '{s+=$2} END{printf "%.1f", s/1e6}' "${COMB_DIR}/nuclear_seq_lengths.tsv")
    echo "核基因组: $NNUC 条序列，共 $TNUC Mb"
    awk -F'\t' -v c="$MITO_CHR" '$1==c{f=1} END{exit !f}' "${COMB_DIR}/nuclear_seq_lengths.tsv" && die "核基因组中已有同名序列 $MITO_CHR"
    MTLIKE=$(awk -F'\t' '$2>=15000 && $2<=18000' "${COMB_DIR}/nuclear_seq_lengths.tsv")
    [ -n "$MTLIKE" ] && die "核基因组中有 15–18 kb 的序列，可能已含线粒体，请先确认: $MTLIKE"

    echo "[$(date)] 写合并 fasta"
    # 中间插入换行，防止核基因组文件末尾没有换行符时与线粒体序列头粘在一起；再去掉空行
    { tr -d '\r' < "$NUC_FA"; echo; tr -d '\r' < "$MITO_FA"; echo; } | awk 'NF > 0' > "${COMB_FA}.tmp" || die "写合并 fasta 失败"
    NOUT=$(grep -c '>' "${COMB_FA}.tmp")
    [ "$NOUT" -eq $((NNUC + 1)) ] || die "合并 fasta 序列数 $NOUT，应为 $((NNUC + 1))"
    mv "${COMB_FA}.tmp" "$COMB_FA"
    rm -rf "${COMB_DIR}/Bisulfite_Genome"      # 清掉中断时留下的不完整索引

    echo "[$(date)] 建 Bismark 索引（约 1–3 小时）"
    bismark_genome_preparation --bowtie2 --parallel $(( THREADS / 2 )) "$COMB_DIR" \
        > "${COMB_DIR}/genome_preparation.log" 2>&1 || die "建索引失败，见 ${COMB_DIR}/genome_preparation.log"
    for d in CT_conversion GA_conversion; do
        ls "${COMB_DIR}/Bisulfite_Genome/${d}/"BS_*.rev.2.bt2* >/dev/null 2>&1 || die "索引不完整: $d"
    done
    echo "$(date '+%F %T')  核 ${NNUC} 条 + 线粒体 ${MITO_CHR}" > "$DONE_IDX"
    echo "[$(date)] 合并参考索引完成"
fi

# ---------------------- 5. 工具函数 ----------------------------------
uniq_pairs() { grep -m1 "Number of paired-end alignments with a unique best hit" "$1" | awk -F'\t' '{print $2}'; }
# 从 splitting report 取某背景的甲基化/未甲基化 C 数
meth_n()   { grep -m1 "Total methylated C's in $2 context"   "$1" | awk -F'\t' '{print $2}'; }
# 注意：甲基化提取的 splitting report 中未甲基化 C 写作 "Total C to T conversions in <背景> context"，
# 比对报告中写作 "Total unmethylated C's in <背景> context"，两种都匹配
unmeth_n() { grep -m1 -E "Total (C to T conversions|unmethylated C's) in $2 context" "$1" | awk -F'\t' '{print $2}'; }
extract() {   # $1 = 去重后的 BAM
    bismark_methylation_extractor -p --no_overlap --comprehensive --gzip --CX --cytosine_report \
        --genome_folder "$MITO_DICT" --parallel "$EXTRACT_PAR" -o . "$1" > "${1%.bam}.extract.log" 2>&1
}

# ---------------------- 6. 逐个样本 ----------------------------------
SUMMARY="${OUTROOT}/pilot_summary.tsv"
echo -e "sample\tpairs\tA_unique\tA_mito_pct\tB_unique\tB_gain_pct\tC_mito_pairs\tC_retained_pct\tA_dedup_retained_pct\tA_CpG\tA_CHG\tA_CHH\tC_CpG\tC_CHG\tC_CHH\tlost_reads_CpG\tA_CpG_calls\tC_CpG_calls" > "$SUMMARY"
FAILED=""

for S in $SAMPLES; do
    echo; echo "[$(date)] ===== $S ====="
    W="${OUTROOT}/${S}"; mkdir -p "$W"; cd "$W" || continue
    R1="${RAWROOT}/${S}/${S}_1.clean.fq.gz"; R2="${RAWROOT}/${S}/${S}_2.clean.fq.gz"
    [ -s "$R1" ] && [ -s "$R2" ] || { echo "找不到 fastq"; FAILED="$FAILED $S"; continue; }

    # 6.1 抽样
    if [ ! -s "${S}_sub_2.fq.gz" ] || [ ! -f sub.done ]; then
        NL=$((NPAIRS * 4))
        ( zcat "$R1" | head -n "$NL" | gzip -1 > "${S}_sub_1.fq.gz" ) || true
        ( zcat "$R2" | head -n "$NL" | gzip -1 > "${S}_sub_2.fq.gz" ) || true
        L1=$(zcat "${S}_sub_1.fq.gz" | wc -l); L2=$(zcat "${S}_sub_2.fq.gz" | wc -l)
        { [ "$L1" -eq "$L2" ] && [ "$L1" -gt 0 ] && [ $((L1 % 4)) -eq 0 ]; } \
            || { echo "抽样行数异常 R1=$L1 R2=$L2"; FAILED="$FAILED $S"; continue; }
        echo $((L1 / 4)) > sub.done
    fi
    NP=$(cat sub.done)

    # 6.2 三种比对
    run_bismark() {   # $1 = 输出名, $2 = 参考目录, 其余为额外参数
        # Bismark v0.25 不允许 --basename 与 --multicore 同时使用。
        # 做法：每种比对在单独的子目录里运行（不加 --basename），完成后把合并好的 BAM 和报告改名移出。
        local B=$1 G=$2; shift 2
        if [ -s "${B}_pe.bam" ] && [ -n "$(uniq_pairs "${B}_PE_report.txt" 2>/dev/null)" ]; then
            echo "  $B 已完成，跳过"; return 0
        fi
        echo "[$(date)]   比对 $B"
        local D="${W}/${B}.bismark_run"
        rm -rf "$D"; mkdir -p "$D/tmp"          # 清掉上次中断留下的子目录
        rm -f "${B}_pe.bam" "${B}_PE_report.txt"
        bismark --genome "$G" $LIBOPT --multicore "$MC" -p "$BT2_P" "$@" \
            -o "$D" --temp_dir "$D/tmp" \
            -1 "${W}/${S}_sub_1.fq.gz" -2 "${W}/${S}_sub_2.fq.gz" > "${B}.bismark.log" 2>&1 || return 1
        # --multicore 时 Bismark 会把各份结果合并成一个 BAM 和一个报告
        local nb nr
        nb=$(find "$D" -maxdepth 1 -name '*_pe.bam' | wc -l)
        nr=$(find "$D" -maxdepth 1 -name '*_PE_report.txt' | wc -l)
        if [ "$nb" -ne 1 ] || [ "$nr" -ne 1 ]; then
            echo "  $B: 输出目录 $D 中有 $nb 个 BAM、$nr 个报告（应各为 1），请检查"; return 1
        fi
        mv "$D"/*_pe.bam "${B}_pe.bam" && mv "$D"/*_PE_report.txt "${B}_PE_report.txt" || return 1
        samtools quickcheck "${B}_pe.bam" || { echo "  ${B}_pe.bam 不完整"; return 1; }
        [ -n "$(uniq_pairs "${B}_PE_report.txt")" ] || { echo "  ${B}_PE_report.txt 中读不到唯一比对数"; return 1; }
        rm -rf "$D"
    }
    run_bismark "${S}_A_mito"      "$MITO_DICT"                         || { echo "A 比对失败"; FAILED="$FAILED $S"; continue; }
    run_bismark "${S}_B_mito_relax" "$MITO_DICT" --score_min L,0,-0.6   || { echo "B 比对失败，见 ${W}/${S}_B_mito_relax.bismark.log"; FAILED="$FAILED $S"; continue; }
    if [ -s "${S}_C_mito_pe.bam" ] && [ -n "$(uniq_pairs "${S}_C_nucmito_PE_report.txt" 2>/dev/null)" ]; then
        echo "  ${S}_C_nucmito 已完成（线粒体部分已过滤出），跳过"
    else
        run_bismark "${S}_C_nucmito" "$COMB_DIR" || { echo "C 比对失败"; FAILED="$FAILED $S"; continue; }
    fi

    # 6.3 C 中只保留比对到线粒体的 read 对（Bismark 输出中两条 mate 相邻，按 RNAME 过滤不会拆散）
    if [ ! -s "${S}_C_mito_pe.bam" ]; then
        samtools view -h "${S}_C_nucmito_pe.bam" \
          | awk -v c="$MITO_CHR" -F'\t' '/^@/ { if ($1=="@SQ" && $2!="SN:"c) next; print; next } $3==c' \
          | samtools view -b -@ 4 -o "${S}_C_mito_pe.bam.tmp" - \
      && mv "${S}_C_mito_pe.bam.tmp" "${S}_C_mito_pe.bam" || { echo "C 过滤失败"; rm -f "${S}_C_mito_pe.bam.tmp"; FAILED="$FAILED $S"; continue; }
    fi

    # 6.4 去重 + 提取
    for B in "${S}_A_mito" "${S}_C_mito"; do
        [ -s "${B}.deduplicated.bam" ] || deduplicate_bismark -p --bam -o "$B" "${B}_pe.bam" > "${B}.dedup.log" 2>&1 \
            || { echo "$B 去重失败"; continue; }
        [ -s "${B}.deduplicated_splitting_report.txt" ] || extract "${B}.deduplicated.bam" \
            || echo "$B 提取失败"
    done

    # 6.5 汇总
    AU=$(uniq_pairs "${S}_A_mito_PE_report.txt"); BU=$(uniq_pairs "${S}_B_mito_relax_PE_report.txt")
    CM=$(( $(samtools view -c -@ 4 "${S}_C_mito_pe.bam") / 2 ))
    AD=$(( $(samtools view -c -@ 4 "${S}_A_mito.deduplicated.bam") / 2 ))
    SA="${S}_A_mito.deduplicated_splitting_report.txt"; SC="${S}_C_mito.deduplicated_splitting_report.txt"
    [ -s "$SA" ] && [ -s "$SC" ] || { echo "缺少 splitting report"; FAILED="$FAILED $S"; continue; }
    for f in "$SA" "$SC"; do for cx in CpG CHG CHH; do
        [ -n "$(meth_n "$f" $cx)" ] && [ -n "$(unmeth_n "$f" $cx)" ] || { echo "无法从 $f 读出 $cx 计数"; FAILED="$FAILED $S"; continue 3; }
    done; done
    row=$(awk -v s="$S" -v np="$NP" -v au="$AU" -v bu="$BU" -v cm="$CM" -v ad="$AD" \
        -v amcg="$(meth_n "$SA" CpG)" -v aucg="$(unmeth_n "$SA" CpG)" \
        -v amchg="$(meth_n "$SA" CHG)" -v auchg="$(unmeth_n "$SA" CHG)" \
        -v amchh="$(meth_n "$SA" CHH)" -v auchh="$(unmeth_n "$SA" CHH)" \
        -v cmcg="$(meth_n "$SC" CpG)" -v cucg="$(unmeth_n "$SC" CpG)" \
        -v cmchg="$(meth_n "$SC" CHG)" -v cuchg="$(unmeth_n "$SC" CHG)" \
        -v cmchh="$(meth_n "$SC" CHH)" -v cuchh="$(unmeth_n "$SC" CHH)" '
        function pct(m,u) { return (m+u>0) ? sprintf("%.3f", 100*m/(m+u)) : "NA" }
        BEGIN {
            lm = amcg - cmcg; ln = (amcg+aucg) - (cmcg+cucg)
            lost = (ln > 0 && lm >= 0) ? sprintf("%.2f", 100*lm/ln) : "NA"
            printf "%s\t%d\t%d\t%.4f\t%d\t%.1f\t%d\t%.1f\t%.1f\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%d\t%d\n",
                s, np, au, 100*au/np, bu, (au>0 ? 100*(bu-au)/au : 0), cm, (au>0 ? 100*cm/au : 0), (au>0 ? 100*ad/au : 0),
                pct(amcg,aucg), pct(amchg,auchg), pct(amchh,auchh), pct(cmcg,cucg), pct(cmchg,cuchg), pct(cmchh,cuchh),
                lost, amcg+aucg, cmcg+cucg }')
    echo "$row" >> "$SUMMARY"
    echo "$row"
    rm -f "${S}_C_nucmito_pe.bam"      # 合并参考的全量 BAM 较大，已过滤出线粒体部分后删除
done

echo; echo "[$(date)] 完成"
column -t "$SUMMARY"
[ -n "$FAILED" ] && echo "未完成样本:$FAILED（详见 $LOG 和各样本目录下的 *.log）"
echo "请发送: $SUMMARY 和 $STRAND_TSV"
