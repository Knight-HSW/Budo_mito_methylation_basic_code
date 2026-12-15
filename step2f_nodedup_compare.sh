#!/bin/bash
# ====================================================================
# 第 2f 步：线粒体 arm C 去重与不去重的比较
#
# 做什么：
#   1  对第 2b 步保留的未去重 BAM（<样本>_C_mito_pe.bam）用与第 2b 步完全相同的参数提取甲基化
#      （--no_overlap --comprehensive --CX --cytosine_report，不截端）
#   2  用同一个第 2c 步脚本、同样的阈值和同一份窗口保留率表，对不去重结果重跑逐位点检验
#      （窗口保留率沿用去重 BAM 算出的值，保证两套结果标记的是同一批窗口，差别只来自去重）
#   3  step2f_dedup_compare.py 比较两套结果：重复结构、整体水平、位点一致性、第 2c 步结果
#
# 不改动第 2b、2c 步的任何文件；所有输出在 ${OUTROOT}/step2f_nodedup/ 下。
#
# 运行（两个脚本和 step2c_mito_site_tests.py 放在同一目录）：
#   cd ${WORK_ROOT}/PBS
#   nohup bash step2f_nodedup_compare.sh > step2f.nohup.out 2>&1 &
# 进度：${OUTROOT}/step2f_nodedup/step2f.log
# 结果：${OUTROOT}/step2f_nodedup/compare/ 下的全部文件
# 中断后重新运行会跳过已完成的样本。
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
OUTROOT="${WORK_ROOT}/Mito_full_v2"
SAMPLES="DZD02 DZD_P HWQ_5 XZ_LN YX_LN"
GAOLIGONG="DZD02 DZD_P HWQ_5"
G_MITO_DICT="${GENOME_ROOT}/Takin_Hu_genomic_Methylation/Takin_Mito_Gaoligong_Methylation_dict"
B_MITO_DICT="${GENOME_ROOT}/Takin_Hu_genomic_Methylation/Takin_Mito_Methylation_dict"
EXTRACT_PAR=4          # 每个样本的 --parallel
NPAR=5                 # 同时提取的样本数（共占 NPAR × EXTRACT_PAR × 约 3 个线程）
SCRIPT_DIR="$(cd "$(dirname "$0")" && pwd)"
STEP2C_PY="${SCRIPT_DIR}/step2c_mito_site_tests.py"
COMPARE_PY="${SCRIPT_DIR}/step2f_dedup_compare.py"

# ---------------------- 2. 环境与检查 --------------------------------
if [ "${CONDA_DEFAULT_ENV:-}" != "$CONDA_ENV" ]; then
    CONDA_BASE="$(conda info --base 2>/dev/null)"
    [ -f "$CONDA_BASE/etc/profile.d/conda.sh" ] || { echo "找不到 conda"; exit 1; }
    source "$CONDA_BASE/etc/profile.d/conda.sh"
    conda activate "$CONDA_ENV" || { echo "无法激活 $CONDA_ENV"; exit 1; }
fi
set -uo pipefail
die() { echo "[$(date)] 错误: $*" >&2; exit 1; }
for t in bismark_methylation_extractor samtools python3; do
    command -v "$t" >/dev/null 2>&1 || die "找不到 $t"
done
[ -s "$STEP2C_PY" ]  || die "找不到 $STEP2C_PY"
[ -s "$COMPARE_PY" ] || die "找不到 $COMPARE_PY"
[ -s "${OUTROOT}/window_retention_full.tsv" ] || die "找不到 ${OUTROOT}/window_retention_full.tsv"
[ -s "${OUTROOT}/step2c/step2c_sample_summary.tsv" ] || die "找不到第 2c 步结果 ${OUTROOT}/step2c/"
grep -c '^OUTROOT = ' "$STEP2C_PY" | grep -qx 1 || die "$STEP2C_PY 中 OUTROOT 配置行不是正好一行"

F="${OUTROOT}/step2f_nodedup"
mkdir -p "$F" || die "无法创建 $F"
LOG="${F}/step2f.log"
exec > >(tee -a "$LOG") 2>&1
echo "[$(date)] 第 2f 步开始；输出目录 $F"

for S in $SAMPLES; do
    for f in "${OUTROOT}/${S}/${S}_C_mito_pe.bam" "${OUTROOT}/${S}/${S}_C_mito.deduplicated.bam" \
             "${OUTROOT}/${S}/${S}_C_mito.deduplicated.CX_report.txt.gz"; do
        [ -s "$f" ] || die "找不到 $f"
    done
    samtools quickcheck "${OUTROOT}/${S}/${S}_C_mito_pe.bam" || die "${S}_C_mito_pe.bam 不完整"
done

# ---------------------- 3. 不去重提取 --------------------------------
extract_nodedup() {   # $1 = 样本；在 ${F}/<样本> 下进行
    local S=$1 G D B cx
    if echo " $GAOLIGONG " | grep -q " $S "; then G="$G_MITO_DICT"; else G="$B_MITO_DICT"; fi
    D="${F}/${S}"; B="${S}_C_mito.nodedup"
    mkdir -p "$D" && cd "$D" || return 1
    if [ -s "${B}.CX_report.txt.gz" ] && [ -s "${B}_splitting_report.txt" ] && [ -s "${B}.M-bias.txt" ]; then
        echo "  $S 已完成，跳过"; return 0
    fi
    # 用软链接给 BAM 起固定的名字，Bismark 输出文件名由此决定
    ln -sf "${OUTROOT}/${S}/${S}_C_mito_pe.bam" "${B}.bam" || return 1
    echo "[$(date)]   $S：提取（参考 $G）"
    bismark_methylation_extractor -p --no_overlap --comprehensive --gzip --CX --cytosine_report \
        --genome_folder "$G" --parallel "$EXTRACT_PAR" -o . "${B}.bam" \
        > "${B}.extract.log" 2>&1 || { echo "  $S 提取失败，见 ${D}/${B}.extract.log"; return 1; }
    [ -s "${B}.CX_report.txt" ] && gzip -f "${B}.CX_report.txt"
    [ -s "${B}.CX_report.txt.gz" ] || { echo "  $S 缺少 ${B}.CX_report.txt.gz"; return 1; }
    [ -s "${B}_splitting_report.txt" ] || { echo "  $S 缺少 ${B}_splitting_report.txt"; return 1; }
    [ -s "${B}.M-bias.txt" ] || { echo "  $S 缺少 ${B}.M-bias.txt"; return 1; }
    echo "[$(date)]   $S 提取完成"
}

PIDS=(); NAMES=()
for S in $SAMPLES; do
    while [ "$(jobs -rp | wc -l)" -ge "$NPAR" ]; do sleep 10; done
    ( extract_nodedup "$S" ) > "${F}/${S}.extract.out" 2>&1 &
    PIDS+=($!); NAMES+=("$S")
done
FAILED=""
for i in "${!PIDS[@]}"; do
    wait "${PIDS[$i]}" || FAILED="$FAILED ${NAMES[$i]}"
    cat "${F}/${NAMES[$i]}.extract.out"
done
[ -z "$FAILED" ] || die "提取失败的样本:$FAILED"

# ---------------------- 4. 对不去重结果重跑第 2c 步 -------------------
# 建一个"视图"目录：文件名与第 2c 步要求的相同，内容指向不去重结果
V="${F}/view"
mkdir -p "$V" || die "无法创建 $V"
ln -sf "${OUTROOT}/window_retention_full.tsv" "${V}/window_retention_full.tsv"
for S in $SAMPLES; do
    mkdir -p "${V}/${S}"
    ln -sf "${F}/${S}/${S}_C_mito.nodedup.CX_report.txt.gz" "${V}/${S}/${S}_C_mito.deduplicated.CX_report.txt.gz"
    ln -sf "${F}/${S}/${S}_C_mito.nodedup.M-bias.txt"       "${V}/${S}/${S}_C_mito.deduplicated.M-bias.txt"
done
if [ -s "${V}/step2c/step2c_sample_summary.tsv" ]; then
    echo "[$(date)] 不去重的第 2c 步结果已存在，跳过"
else
    # 复制一份第 2c 步脚本，只改 OUTROOT 一行
    sed "s#^OUTROOT = .*#OUTROOT = \"${V}\"#" "$STEP2C_PY" > "${F}/step2c_nodedup_view.py" || die "生成第 2c 步副本失败"
    grep -qx "OUTROOT = \"${V}\"" "${F}/step2c_nodedup_view.py" || die "第 2c 步副本的 OUTROOT 未改成 $V"
    echo "[$(date)] 对不去重结果运行第 2c 步"
    python3 "${F}/step2c_nodedup_view.py" > "${F}/step2c_nodedup.log" 2>&1 \
        || die "第 2c 步（不去重）失败，见 ${F}/step2c_nodedup.log"
    [ -s "${V}/step2c/step2c_sample_summary.tsv" ] || die "第 2c 步（不去重）没有生成样本汇总"
fi

# ---------------------- 5. 比较 --------------------------------------
echo "[$(date)] 比较去重与不去重"
sed -e "s#^OUTROOT = .*#OUTROOT = \"${OUTROOT}\"#" "$COMPARE_PY" > "${F}/step2f_dedup_compare_run.py"
python3 "${F}/step2f_dedup_compare_run.py" || die "比较脚本失败"
cp "${V}/step2c/step2c_sample_summary.tsv" "${F}/compare/nodedup_step2c_sample_summary.tsv"
cp "${V}/step2c/step2c_site_tests.tsv.gz"  "${F}/compare/nodedup_step2c_site_tests.tsv.gz"
for S in $SAMPLES; do
    cp "${F}/${S}/${S}_C_mito.nodedup_splitting_report.txt" "${F}/compare/"
done
echo "[$(date)] 第 2f 步全部完成。请发送 ${F}/compare/ 目录下的全部文件"
