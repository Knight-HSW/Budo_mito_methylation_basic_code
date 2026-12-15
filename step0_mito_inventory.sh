#!/bin/bash
# ====================================================================
# 第 0 步：盘点现有线粒体甲基化结果（只读，不修改任何已有文件）
#   1) 每个样本：分片 BAM 是否完整、是否已合并/去重/提取、比对报告汇总
#   2) 比对用的参考序列（BAM 头中的 @SQ：序列名与长度）
#   3) Bismark 运行参数（建库方向、参考基因组路径）
#   4) 核基因组参考目录：是否已有 Bismark 索引、是否含线粒体序列
#   5) 后续步骤所需软件是否已安装
# 运行：
#   cd <repo>/results/code/PBS
#   nohup bash step0_mito_inventory.sh > step0.nohup.out 2>&1 &
# 结果：${OUTDIR}/mito_inventory_report.txt —— 请把这个文件发给我
# ====================================================================

# ---------------------------------------------------------------------------
# 根目录：用环境变量覆盖，不必改脚本本体
#   WORK_ROOT    结果与 reads 根目录（服务器 17T 盘上的位置）
#   GENOME_ROOT  参考基因组根目录（服务器 20T 盘上的位置）
# ---------------------------------------------------------------------------
WORK_ROOT="${WORK_ROOT:-$HOME/takin_work}"
GENOME_ROOT="${GENOME_ROOT:-$HOME/takin_genome}"


# ---------------------- 配置 ----------------------------------------
CONDA_ENV="bismark"
MITO_ROOT="${WORK_ROOT}/Mito_Methylation_Result"
RAWROOT="${WORK_ROOT}/WGBS_Data"
GENOME_DIR="${GENOME_ROOT}/Takin_Hu_genomic_Methylation"   # 核基因组（及可能的索引）所在目录
OUTDIR="${WORK_ROOT}/Mito_check"
SAMPLES="DZD02 DZD_P HWQ_5 XZ_LN YX_LN"
THREADS=8

# ---------------------- 环境 ----------------------------------------
if [ "${CONDA_DEFAULT_ENV:-}" != "$CONDA_ENV" ]; then
    CONDA_BASE="$(conda info --base 2>/dev/null)"
    [ -f "$CONDA_BASE/etc/profile.d/conda.sh" ] || { echo "找不到 conda"; exit 1; }
    source "$CONDA_BASE/etc/profile.d/conda.sh"
    conda activate "$CONDA_ENV" || { echo "无法激活 $CONDA_ENV"; exit 1; }
fi
set -uo pipefail
mkdir -p "$OUTDIR"
REPORT="${OUTDIR}/mito_inventory_report.txt"
exec > >(tee "$REPORT") 2>&1
sec() { echo; echo "######## $* ########"; }

echo "生成时间: $(date)"
echo "主机: $(hostname)   核数: $(nproc)   内存: $(free -g | awk '/Mem:/{print $2" GB"}')"

# ---------------------- 1. 软件 -------------------------------------
sec "1. 软件（后续步骤需要）"
for t in bismark deduplicate_bismark bismark_methylation_extractor bowtie2 samtools python3 seqkit cgmaptools Rscript; do
    printf "  %-30s %s\n" "$t" "$(command -v "$t" || echo '未找到')"
done
if command -v Rscript >/dev/null 2>&1; then
    Rscript -e 'for (p in c("DSS","bsseq","GenomicRanges")) cat(sprintf("  R 包 %-15s %s\n", p, if (requireNamespace(p, quietly=TRUE)) as.character(packageVersion(p)) else "未安装"))' 2>/dev/null
fi
python3 -c "import sys; print('  python', sys.version.split()[0])"
for m in numpy pandas scipy pysam; do
    python3 -c "import $m; print('  python 包 $m', $m.__version__)" 2>/dev/null || echo "  python 包 $m 未安装"
done

# ---------------------- 2. 每个样本 ---------------------------------
for S in $SAMPLES; do
    D="${MITO_ROOT}/${S}"
    sec "2. 样本 ${S}  (${D})"
    [ -d "$D" ] || { echo "  目录不存在"; continue; }

    echo "  [原始 fastq]"
    ls -l "${RAWROOT}/${S}/${S}"_[12].clean.fq.gz 2>/dev/null | awk '{printf "    %s  %.2f GB\n", $NF, $5/1e9}'

    echo "  [目录内文件类型统计]"
    ls -1 "$D" | sed -E 's/.*\.temp\.[0-9]+_/<temp分片>_/' | sed -E 's/^.*(_bismark_bt2_.*)$/\1/' \
        | sort | uniq -c | awk '{printf "    %4d  %s\n", $1, $2}'

    # 2.1 分片检查
    SHARDS=$(ls "$D"/*.temp.*_bismark_bt2_pe.bam 2>/dev/null | grep -v deduplicated | sort -V)
    NSH=$(echo "$SHARDS" | grep -c . || true)
    echo "  [分片 BAM] 数量: $NSH"
    if [ "$NSH" -gt 0 ]; then
        printf "    %-6s %-8s %-10s %-14s %-14s\n" shard bam_ok report pairs_analysed unique_pairs
        TOT_A=0; TOT_U=0; BAD=0
        for B in $SHARDS; do
            N=$(echo "$B" | sed -E 's/.*\.temp\.([0-9]+)_bismark.*/\1/')
            R=$(ls "$D"/*.temp."${N}"_bismark_bt2_PE_report.txt 2>/dev/null | head -n 1)
            samtools quickcheck "$B" 2>/dev/null && OK=yes || { OK=no; BAD=$((BAD+1)); }
            A=NA; U=NA; RS=missing
            if [ -n "$R" ] && [ -s "$R" ]; then
                A=$(grep -m1 "Sequence pairs analysed in total" "$R" | awk -F'\t' '{print $2}')
                U=$(grep -m1 "Number of paired-end alignments with a unique best hit" "$R" | awk -F'\t' '{print $2}')
                [ -n "$U" ] && RS=complete || { RS=partial; BAD=$((BAD+1)); }
            else
                BAD=$((BAD+1))
            fi
            [[ "$A" =~ ^[0-9]+$ ]] && TOT_A=$((TOT_A+A))
            [[ "$U" =~ ^[0-9]+$ ]] && TOT_U=$((TOT_U+U))
            printf "    %-6s %-8s %-10s %-14s %-14s\n" "$N" "$OK" "$RS" "${A:-NA}" "${U:-NA}"
        done
        echo "    合计: pairs_analysed=$TOT_A  unique_pairs=$TOT_U  有问题的分片=$BAD"
    fi

    # 2.2 合并后的 BAM / 下游结果
    echo "  [非分片的 Bismark 结果]"
    ls -l "$D" | grep -v "\.temp\." | grep -E "bismark|M-bias|CX_report|CpG_report|cov.gz|bedGraph|deduplicat" \
        | awk '{printf "    %10s  %s\n", $5, $NF}'
    echo "  [下游结果来自哪个分片]"
    ls -1 "$D" | grep -E "deduplicated|M-bias|CpG_report|CX_report|cov.gz" | sed -E 's/.*\.temp\.([0-9]+)_.*/temp.\1/' | sort | uniq -c \
        | awk '{printf "    %4d 个文件  %s\n", $1, $2}'

    # 2.3 参考序列与运行参数
    B1=$(ls "$D"/*_bismark_bt2_pe.bam 2>/dev/null | grep -v deduplicated | head -n 1)
    if [ -n "$B1" ]; then
        echo "  [BAM 头 @SQ（参考序列）] 来自 $(basename "$B1")"
        NSQ=$(samtools view -H "$B1" | grep -c "^@SQ")
        echo "    序列条数: $NSQ"
        samtools view -H "$B1" | grep "^@SQ" | head -n 5 | sed 's/^/    /'
        echo "    长度在 15–18 kb 的序列（线粒体候选）:"
        samtools view -H "$B1" | awk -F'\t' '/^@SQ/{sn="";ln=0; for(i=2;i<=NF;i++){if($i~/^SN:/)sn=substr($i,4); if($i~/^LN:/)ln=substr($i,4)} if(ln>=15000&&ln<=18000) print "      "sn"\t"ln}'
        echo "  [@PG 行]"
        samtools view -H "$B1" | grep "^@PG" | cut -c1-300 | sed 's/^/    /'
    fi
    R1=$(ls "$D"/*_bismark_bt2_PE_report.txt 2>/dev/null | head -n 1)
    if [ -n "$R1" ]; then
        echo "  [Bismark 报告中的运行参数] 来自 $(basename "$R1")"
        grep -E "Bismark report for|against the bisulfite genome|Option '--|directional|Mapping efficiency" "$R1" | cut -c1-300 | sed 's/^/    /'
    fi

    # 2.4 已有 M-bias / 甲基化汇总（若有）
    MB=$(ls "$D"/*M-bias.txt 2>/dev/null | head -n 1)
    [ -n "$MB" ] && { echo "  [M-bias 文件] $(basename "$MB")"; }
    SP=$(ls "$D"/*splitting_report.txt 2>/dev/null | head -n 1)
    if [ -n "$SP" ]; then
        echo "  [splitting report 甲基化汇总] $(basename "$SP")"
        grep -E "Total number of C|C methylated in|Total methylated C|Total unmethylated C" "$SP" | sed 's/^/    /'
    fi
done

# ---------------------- 3. 核基因组参考目录 -------------------------
sec "3. 核基因组参考目录 ${GENOME_DIR}"
find "$GENOME_DIR" -maxdepth 2 \( -name "*.fa" -o -name "*.fasta" -o -name "*.fna" -o -name "*.fa.gz" -o -name "*.fasta.gz" -o -name "*.fna.gz" -o -name "*.fai" -o -type d \) \
    -printf "  %10s  %p\n" 2>/dev/null | head -n 60
echo "  [Bismark 索引] (Bisulfite_Genome 目录)"
find "$GENOME_DIR" -maxdepth 3 -type d -name "Bisulfite_Genome" -printf "  %p\n" 2>/dev/null
echo "  [各 fasta 的序列条数、总长度、15–18 kb 的序列]"
for F in $(find "$GENOME_DIR" -maxdepth 2 \( -name "*.fa" -o -name "*.fasta" -o -name "*.fna" \) 2>/dev/null); do
    echo "  $F"
    if [ -s "${F}.fai" ]; then
        awk '{n++; t+=$2; if($2>=15000&&$2<=18000) m=m"      "$1"\t"$2"\n"} END{printf "    序列 %d 条，总长 %.1f Mb\n%s", n, t/1e6, m}' "${F}.fai"
    else
        awk '/^>/{if(name!=""){n++; t+=l; if(l>=15000&&l<=18000) m=m"      "name"\t"l"\n"} name=substr($1,2); l=0; next} {l+=length($0)}
             END{if(name!=""){n++; t+=l; if(l>=15000&&l<=18000) m=m"      "name"\t"l"\n"} printf "    序列 %d 条，总长 %.1f Mb\n%s", n, t/1e6, m}' "$F"
    fi
done

echo; echo "完成: $(date)"
echo "报告: $REPORT"
