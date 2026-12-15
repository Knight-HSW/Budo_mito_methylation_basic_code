#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
第 2c 步：线粒体逐位点甲基化检验（只用标准库，兼容 bismark 环境自带的 Python 3.9）

输入（第 2b 步输出，只读）：
  ${OUTROOT}/<样本>/<样本>_C_mito.deduplicated.CX_report.txt.gz
  ${OUTROOT}/<样本>/<样本>_C_mito.deduplicated.M-bias.txt
  ${OUTROOT}/window_retention_full.tsv
  两个线粒体参考 fasta（在 Bismark 索引目录中）

检验：
  每个 C 位点（按链分开，不合并两条链）检验甲基化是否高于背景。
  背景均值 = 该样本 lambda 在同一序列背景（CG/CHG/CHH）下的非转化率。
  1) 二项检验（方案原定，忽略位点间过度离散，偏宽松）
  2) beta-二项检验（主结果）：过度离散 rho 用同一样本线粒体 CHH 位点估计
     （哺乳动物线粒体 CHH 视为无甲基化，作为样本内部的阴性对照）
  每个样本、每种序列背景分别做 BH 校正。
  判定为甲基化：q < 0.05，且甲基化水平比背景高 >= 1 个百分点，且深度 >= MIN_DEPTH。
  同样的检验也用在 CHH 位点上，CHH 的"阳性"数就是这套检验的假阳性水平。

运行：
  conda activate bismark
  cd ${WORK_ROOT}/PBS
  python3 step2c_mito_site_tests.py > step2c.log 2>&1
输出：${OUTROOT}/step2c/ 下的 *.tsv 和 step2c_report.txt
"""

import os
# 根目录：用环境变量覆盖，不必改脚本本体
WORK_ROOT = os.environ.get("WORK_ROOT", os.path.expanduser("~/takin_work"))
GENOME_ROOT = os.environ.get("GENOME_ROOT", os.path.expanduser("~/takin_genome"))
import gzip, math, os, sys, glob, re
from collections import defaultdict

# ---------------------- 1. 配置（只改这里） --------------------------
OUTROOT = WORK_ROOT + "/Mito_full_v2"
G_MITO_DICT = GENOME_ROOT + "/Takin_Hu_genomic_Methylation/Takin_Mito_Gaoligong_Methylation_dict"
B_MITO_DICT = GENOME_ROOT + "/Takin_Hu_genomic_Methylation/Takin_Mito_Methylation_dict"
SAMPLES = ["DZD02", "DZD_P", "HWQ_5", "XZ_LN", "YX_LN"]
GAOLIGONG = ["DZD02", "DZD_P", "HWQ_5"]           # 其余按不丹处理
MIN_DEPTH = 10          # 低于此深度的位点只报告、不检验
MIN_DIFF_PP = 1.0       # 判定为甲基化所需的最小差值（百分点）
FDR = 0.05
EDGE_BP = 300           # 线性参考两端各 300 bp 标为 edge（跨越首尾的 reads 比对不上）
LOW_RET = 0.9           # 窗口保留率（C/A 深度比）低于此值标为 low_retention
WIN = 100
RHO_MIN_DEPTH = 20      # 估计过度离散时使用的 CHH 位点最小深度

# 第 1 步 lambda 对照的非转化率（%），来自 lambda_conversion_summary.tsv（100 - conv_*_pct）
LAMBDA_NONCONV_PCT = {
    "DZD02": {"CG": 0.444, "CHG": 0.532, "CHH": 0.567},
    "DZD_P": {"CG": 0.465, "CHG": 0.496, "CHH": 0.555},
    "HWQ_5": {"CG": 0.532, "CHG": 0.558, "CHH": 0.648},
    "XZ_LN": {"CG": 0.456, "CHG": 0.507, "CHH": 0.558},
    "YX_LN": {"CG": 0.487, "CHG": 0.512, "CHH": 0.556},
}

# 线粒体注释（PQ740950.1_features.bed，0-based 半开区间；高黎贡一致序列只有 SNV，坐标相同）
FEATURES = [
    (0, 68, "trnPhe"),
    (68, 1023, "rrnS"),
    (1023, 1090, "trnVal"),
    (1091, 2662, "rrnL"),
    (2662, 2737, "trnLeu1"),
    (2739, 3695, "ND1"),
    (3695, 3764, "trnIle"),
    (3761, 3833, "trnGln"),
    (3835, 3904, "trnMet"),
    (3904, 4946, "ND2"),
    (4946, 5013, "trnTrp"),
    (5014, 5083, "trnAla"),
    (5084, 5157, "trnAsn"),
    (5150, 5199, "OriL"),
    (5189, 5257, "trnCys"),
    (5257, 5325, "trnTyr"),
    (5326, 6871, "COX1"),
    (6868, 6937, "trnSer1"),
    (6944, 7012, "trnAsp"),
    (7013, 7697, "COX2"),
    (7699, 7767, "trnLys"),
    (7768, 7969, "ATP8"),
    (7929, 8610, "ATP6"),
    (8609, 9393, "COX3"),
    (9393, 9462, "trnGly"),
    (9462, 9808, "ND3"),
    (9808, 9878, "trnArg"),
    (9878, 10175, "ND4L"),
    (10168, 11546, "ND4"),
    (11546, 11615, "trnHis"),
    (11615, 11675, "trnSer2"),
    (11676, 11746, "trnLeu2"),
    (11746, 13567, "ND5"),
    (13550, 14078, "ND6"),
    (14078, 14147, "trnGlu"),
    (14151, 15291, "CYTB"),
    (15294, 15364, "trnThr"),
    (15363, 15429, "trnPro"),
    (15429, 16580, "D-loop"),
]

# 第 2a 步中旧参考和新参考都低保留、不丹也低保留的 59 个 100 bp 窗口（起点，0-based）
SHARED_NUMT_WIN_START0 = [300, 500, 600, 700, 800, 900, 1000, 1200, 1300, 1600, 1700, 1900, 2000, 2100, 2200, 2300, 2400, 2500, 2700, 2800, 3200, 3300, 3600, 3700, 4300, 4400, 4900, 5000, 5100, 5200, 5300, 5700, 6200, 6300, 6400, 6500, 6800, 6900, 7000, 7500, 7600, 9000, 10000, 10100, 10200, 10600, 11000, 11100, 11600, 11700, 12100, 12200, 12300, 12400, 14500, 14600, 14700, 14800, 16200]

# WGS 发现的、一致序列中没有修正的变异位点（低频异质性、NUMT 驱动的少数等位基因、
# 两个不丹样本的主等位基因、高黎贡的多聚 A 插入），每个变异前后各 2 bp，0-based
VARIANT_FLAG_BED = [
    (1486, 1491, "INDEL:CAAAAA>CAAAAAA"),
    (2196, 2201, "SNV:T>C"),
    (2276, 2281, "SNV:A>G"),
    (2317, 2322, "SNV:G>A"),
    (2318, 2323, "SNV:T>C"),
    (2332, 2337, "SNV:G>A"),
    (2334, 2339, "SNV:C>T"),
    (2370, 2375, "SNV:C>T"),
    (2371, 2376, "SNV:G>A"),
    (2625, 2630, "SNV:C>T"),
    (2626, 2631, "SNV:C>T"),
    (2637, 2642, "SNV:T>A"),
    (2638, 2643, "SNV:A>C"),
    (2657, 2662, "SNV:C>T"),
    (2658, 2663, "SNV:C>T"),
    (2707, 2712, "SNV:C>T"),
    (2735, 2740, "SNV:A>G"),
    (2751, 2756, "SNV:C>T"),
    (2754, 2759, "SNV:C>T"),
    (2755, 2760, "SNV:T>C"),
    (6514, 6519, "SNV:T>C"),
    (6517, 6522, "SNV:C>A"),
    (6518, 6523, "SNV:T>C"),
    (6542, 6547, "SNV:G>A"),
    (6543, 6548, "SNV:A>C"),
    (8439, 8444, "SNV:T>C"),
    (13102, 13107, "SNV:A>G"),
    (13893, 13898, "SNV:T>C"),
    (13905, 13910, "SNV:A>G"),
    (13916, 13921, "SNV:A>G"),
    (13917, 13922, "SNV:A>G"),
    (13923, 13928, "SNV:A>G"),
    (13929, 13934, "SNV:A>C"),
    (15932, 15937, "INDEL:TAAAAA>TAAAA"),
    (16431, 16436, "INDEL:TCCCCCCC>TCCCCCCCC"),
    (16431, 16436, "INDEL:TCCCCCCC>TTCCCCCCCC"),
    (16431, 16436, "SNV:T>C"),
]

# ---------------------- 2. 工具函数 ----------------------------------
def die(msg):
    sys.stderr.write("错误: " + msg + "\n"); sys.exit(1)

def log(msg):
    sys.stdout.write(msg + "\n"); sys.stdout.flush()

def read_fasta(d):
    fs = [f for ext in ("*.fa", "*.fasta", "*.fna") for f in glob.glob(os.path.join(d, ext))]
    if len(fs) != 1:
        die("%s 中应只有 1 个 fasta，现有 %d 个" % (d, len(fs)))
    name, seq = None, []
    with open(fs[0]) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    die("%s 中有多条序列" % fs[0])
                name = line[1:].split()[0]
            elif line:
                seq.append(line.upper())
    return name, "".join(seq)

def logsumexp(a, b):
    if a == -math.inf: return b
    if b == -math.inf: return a
    m = max(a, b)
    return m + math.log(math.exp(a - m) + math.exp(b - m))

def lbeta(a, b):
    return math.lgamma(a) + math.lgamma(b) - math.lgamma(a + b)

def lchoose(n, k):
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)

def upper_tail(k, n, mu, rho):
    """P(X >= k)，X ~ 二项(n, mu)（rho = 0）或 beta-二项(n, mu, rho)"""
    if k <= 0: return 1.0
    if k > n: return 0.0
    if rho <= 0:
        lp, lq = math.log(mu), math.log1p(-mu)
        lpmf = lambda j: lchoose(n, j) + j * lp + (n - j) * lq
    else:
        a = mu * (1 - rho) / rho; b = (1 - mu) * (1 - rho) / rho
        lb0 = lbeta(a, b)
        lpmf = lambda j: lchoose(n, j) + lbeta(j + a, n - j + b) - lb0
    mode = n * mu
    tot = -math.inf
    for j in range(k, n + 1):
        t = lpmf(j)
        tot = logsumexp(tot, t)
        if j > mode and t < tot - 40:      # 过了众数且已可忽略
            break
    return min(1.0, math.exp(tot))

def bh(pvals):
    """Benjamini-Hochberg；pvals 中 None 保持 None"""
    idx = [i for i, p in enumerate(pvals) if p is not None]
    m = len(idx)
    q = [None] * len(pvals)
    if m == 0: return q
    order = sorted(idx, key=lambda i: pvals[i])
    prev = 1.0
    for r in range(m - 1, -1, -1):
        i = order[r]
        v = min(prev, pvals[i] * m / (r + 1))
        q[i] = v; prev = v
    return q

def rho_mom(sites, p):
    """矩估计 beta-二项过度离散：sites = [(k, n)]，p = 合并比例"""
    if not sites or p <= 0 or p >= 1: return 0.0
    S = sum((k - n * p) ** 2 for k, n in sites)
    base = sum(n * p * (1 - p) for k, n in sites)
    den = p * (1 - p) * sum(n * (n - 1) for k, n in sites)
    if den <= 0: return 0.0
    return max(0.0, (S - base) / den)

def feature_of(pos0):
    hit = [f[2] for f in FEATURES if f[0] <= pos0 < f[1]]
    return ",".join(hit) if hit else "intergenic"

def in_intervals(pos0, iv):
    return any(s <= pos0 < e for s, e, _ in iv)

def pct(m, n):
    return 100.0 * m / n if n > 0 else float("nan")

def fmt(x, d=4):
    if x is None: return "NA"
    if isinstance(x, float):
        if math.isnan(x): return "NA"
        if x != 0 and abs(x) < 1e-3: return "%.3e" % x
        return ("%." + str(d) + "f") % x
    return str(x)

def parse_mbias(path):
    """返回 {(context, read): [(pos, meth, unmeth), ...]}"""
    out, key = {}, None
    with open(path) as fh:
        for line in fh:
            line = line.rstrip("\n")
            m = re.match(r"^(CpG|CHG|CHH) context \((R[12])\)", line)
            if m:
                key = (m.group(1), m.group(2)); out[key] = []; continue
            f = line.split("\t")
            if key and len(f) >= 3 and f[0].isdigit():
                out[key].append((int(f[0]), int(f[1]), int(f[2])))
    return out

# ---------------------- 3. 检查输入 ----------------------------------
for S in SAMPLES:
    if S not in LAMBDA_NONCONV_PCT: die("缺少 %s 的 lambda 背景" % S)
g_name, g_seq = read_fasta(G_MITO_DICT)
b_name, b_seq = read_fasta(B_MITO_DICT)
if len(g_seq) != len(b_seq):
    die("两条线粒体参考长度不同（%d / %d），坐标不能直接对应" % (len(g_seq), len(b_seq)))
L = len(g_seq)
cg_g = set(i for i in range(L - 1) if g_seq[i:i + 2] == "CG")
cg_b = set(i for i in range(L - 1) if b_seq[i:i + 2] == "CG")
log("高黎贡参考 %s：%d bp，CpG %d；不丹参考 %s：CpG %d；两者共有 CpG %d"
    % (g_name, L, len(cg_g), b_name, len(cg_b), len(cg_g & cg_b)))

def cpg_start0(pos1, strand):
    """CX report 中 CpG 胞嘧啶的位置 → CpG 二核苷酸起点（0-based）"""
    return pos1 - 1 if strand == "+" else pos1 - 2

# 窗口保留率
ret = defaultdict(dict)
wf = os.path.join(OUTROOT, "window_retention_full.tsv")
if os.path.exists(wf):
    with open(wf) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        ci = {h: i for i, h in enumerate(hdr)}
        for line in fh:
            f = line.rstrip("\n").split("\t")
            try:
                ret[f[ci["sample"]]][int(f[ci["start0"]])] = (float(f[ci["retained"]]) if f[ci["retained"]] != "NA" else None)
            except (KeyError, ValueError, IndexError):
                continue
else:
    log("警告: 没有 %s，不标注 low_retention" % wf)
SHARED = set(SHARED_NUMT_WIN_START0)

OUT = os.path.join(OUTROOT, "step2c"); os.makedirs(OUT, exist_ok=True)

# ---------------------- 4. 逐样本 ------------------------------------
site_cols = ["sample", "subspecies", "pos", "strand", "context", "trinuc", "meth", "unmeth", "depth",
             "meth_pct", "bg_pct", "diff_pp", "p_binom", "q_binom", "p_bb", "q_bb", "call",
             "feature", "window_start0", "window_retention", "cpg_start0", "cpg_in_both_refs", "flags"]
fsite = gzip.open(os.path.join(OUT, "step2c_site_tests.tsv.gz"), "wt")
fsite.write("\t".join(site_cols) + "\n")
sample_rows, region_rows, window_rows, mb_rows, mb_long = [], [], [], [], []
shared_matrix = defaultdict(dict)      # (cpg_start0, strand) -> sample -> (meth, depth)
failed = []

for S in SAMPLES:
    sub = "Gaoligong" if S in GAOLIGONG else "Bhutan"
    chrom_expected = g_name if S in GAOLIGONG else b_name
    cx = os.path.join(OUTROOT, S, S + "_C_mito.deduplicated.CX_report.txt.gz")
    mb = os.path.join(OUTROOT, S, S + "_C_mito.deduplicated.M-bias.txt")
    if not os.path.exists(cx):
        log("%s: 缺少 %s，跳过" % (S, cx)); failed.append(S); continue
    log("%s: 读取 %s" % (S, cx))
    sites = []
    chroms = set()
    with gzip.open(cx, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 7: continue
            chroms.add(f[0])
            m, u = int(f[3]), int(f[4])
            sites.append([int(f[1]), f[2], f[5], f[6], m, u])
    if chroms != {chrom_expected}:
        log("%s: CX report 中的序列名 %s 与参考 %s 不符，跳过" % (S, sorted(chroms), chrom_expected))
        failed.append(S); continue
    lam = LAMBDA_NONCONV_PCT[S]
    seqS = g_seq if S in GAOLIGONG else b_seq

    # 标注
    for s in sites:
        pos1, strand, ctx = s[0], s[1], s[2]
        pos0 = pos1 - 1
        w0 = (pos0 // WIN) * WIN
        r = ret.get(S, {}).get(w0)
        flags = []
        if pos1 <= EDGE_BP or pos1 > L - EDGE_BP: flags.append("edge")
        if r is not None and r < LOW_RET: flags.append("low_retention")
        if w0 in SHARED: flags.append("shared_NUMT_2a")
        if in_intervals(pos0, VARIANT_FLAG_BED): flags.append("variant")
        c0 = cpg_start0(pos1, strand) if ctx == "CG" else None
        both = (c0 in cg_g and c0 in cg_b) if c0 is not None else None
        s.extend([w0, r, c0, both, flags])
    # sanity：+ 链 CG 位点应与参考一致
    bad = sum(1 for s in sites if s[2] == "CG" and s[8] is not None and seqS[s[8]:s[8] + 2] != "CG")
    if bad:
        log("%s: 警告: %d 个 CG 位点与参考序列不符" % (S, bad))

    # 过度离散：用干净的 CHH 位点估计
    chh = [(s[4], s[4] + s[5]) for s in sites if s[2] == "CHH" and s[4] + s[5] >= RHO_MIN_DEPTH and not s[10]]
    p_chh = sum(k for k, n in chh) / float(sum(n for k, n in chh)) if chh else 0.0
    rho = rho_mom(chh, p_chh)
    log("%s: 干净 CHH 位点 %d 个，合并 %.3f%%，过度离散 rho = %.3e" % (S, len(chh), 100 * p_chh, rho))

    # 检验
    res = {}
    for ctx, lk in (("CG", "CG"), ("CHG", "CHG"), ("CHH", "CHH")):
        mu = lam[lk] / 100.0
        idx = [i for i, s in enumerate(sites) if s[2] == ctx]
        pb, pbb = [], []
        for i in idx:
            k, n = sites[i][4], sites[i][4] + sites[i][5]
            if n >= MIN_DEPTH:
                pb.append(upper_tail(k, n, mu, 0.0)); pbb.append(upper_tail(k, n, mu, rho))
            else:
                pb.append(None); pbb.append(None)
        qb, qbb = bh(pb), bh(pbb)
        for j, i in enumerate(idx):
            res[i] = (lam[lk], pb[j], qb[j], pbb[j], qbb[j])

    # 写位点表，统计
    st = defaultdict(lambda: [0, 0, 0, 0, 0])     # key -> [meth, total, n_sites_tested, n_call_bb, n_call_binom]
    excess = []
    for i, s in enumerate(sites):
        pos1, strand, ctx, tri, m, u, w0, r, c0, both, flags = s
        n = m + u
        bg, pbn, qbn, pbb, qbb = res[i]
        mp = pct(m, n)
        diff = mp - bg if n > 0 else float("nan")
        call = "NA"
        if pbb is not None:
            call = "methylated" if (qbb < FDR and diff >= MIN_DIFF_PP) else "background"
        call_b = (pbn is not None and qbn < FDR and diff >= MIN_DIFF_PP)
        fsite.write("\t".join(fmt(x) for x in [S, sub, pos1, strand, ctx, tri, m, u, n, mp, bg, diff,
                    pbn, qbn, pbb, qbb, call, feature_of(pos1 - 1), w0, r, c0,
                    ("NA" if both is None else ("yes" if both else "no")), (",".join(flags) if flags else "clean")]) + "\n")
        keys = [(ctx, "all"), (ctx, "clean" if not flags else "flagged")]
        if "low_retention" in flags: keys.append((ctx, "low_retention"))
        if "shared_NUMT_2a" in flags: keys.append((ctx, "shared_NUMT_2a"))
        if ctx == "CG" and both: keys.append((ctx, "both_refs_clean" if not flags else "both_refs_flagged"))
        keys.append((ctx, "strand" + strand))
        for kk in keys:
            a = st[kk]; a[0] += m; a[1] += n
            if pbb is not None:
                a[2] += 1; a[3] += (call == "methylated"); a[4] += call_b
        if ctx == "CG" and n > 0:
            excess.append(m - n * bg / 100.0)
        if ctx == "CG" and both and n > 0:
            shared_matrix[(c0, strand)][S] = (m, n)
    # 窗口与区域汇总（CpG 和 CHH 合并计数）
    agg_w = defaultdict(lambda: [0, 0, 0, 0])
    agg_r = defaultdict(lambda: [0, 0, 0, 0])
    for s in sites:
        pos1, strand, ctx, tri, m, u, w0 = s[:7]
        if ctx not in ("CG", "CHH"): continue
        off = 0 if ctx == "CG" else 2
        for agg, key in ((agg_w, w0), (agg_r, feature_of(pos1 - 1))):
            agg[key][off] += m; agg[key][off + 1] += m + u
    for w0 in sorted(agg_w):
        a = agg_w[w0]; r = ret.get(S, {}).get(w0)
        window_rows.append([S, sub, w0, w0 + WIN, a[0], a[1], pct(a[0], a[1]), a[2], a[3], pct(a[2], a[3]),
                            pct(a[0], a[1]) - pct(a[2], a[3]) if a[1] and a[3] else float("nan"),
                            r, ("yes" if w0 in SHARED else "no")])
    for f0, f1, nm in FEATURES:
        a = agg_r.get(nm)
        if not a: continue
        region_rows.append([S, sub, nm, a[0], a[1], pct(a[0], a[1]), a[2], a[3], pct(a[2], a[3]),
                            pct(a[0], a[1]) - pct(a[2], a[3]) if a[1] and a[3] else float("nan")])

    # 过量甲基化是否集中：最高 10 个 CpG 位点占全部正向过量的比例
    pos_ex = sorted([e for e in excess if e > 0], reverse=True)
    top10 = sum(pos_ex[:10]) / sum(pos_ex) if pos_ex else float("nan")
    net_ex = sum(excess)

    def g(ctx, k):
        a = st.get((ctx, k), [0, 0, 0, 0, 0]); return a
    row = [S, sub, rho]
    for ctx in ("CG", "CHG", "CHH"):
        a = g(ctx, "all"); row += [pct(a[0], a[1]), a[1]]
    row += [lam["CG"], lam["CHG"], lam["CHH"]]
    for k in ("clean", "flagged", "low_retention", "shared_NUMT_2a", "both_refs_clean", "strand+", "strand-"):
        a = g("CG", k); row += [pct(a[0], a[1]), a[1]]
    a = g("CHH", "clean"); row += [pct(a[0], a[1])]
    for ctx in ("CG", "CHH"):
        a = g(ctx, "all"); row += [a[2], a[3], a[4]]
    row += [net_ex, top10]
    sample_rows.append(row)

    # M-bias
    if os.path.exists(mb):
        mbd = parse_mbias(mb)
        for (ctx, rd), v in sorted(mbd.items()):
            for p, m, u in v:
                mb_long.append([S, ctx, rd, p, m, u, pct(m, m + u)])
            tm = sum(m for p, m, u in v); tn = sum(m + u for p, m, u in v)
            if tn == 0: continue
            overall = pct(tm, tn)
            def seg(sel):
                mm = sum(m for p, m, u in sel); nn = sum(m + u for p, m, u in sel); return pct(mm, nn)
            first5 = seg(v[:5]); last5 = seg([x for x in v if x[1] + x[2] > 0][-5:])
            # 偏离总体超过 3 个标准误、且绝对差 > 0.5 个百分点的位置
            dev = []
            for p, m, u in v:
                n = m + u
                if n < 100: continue
                pp = overall / 100.0
                se = math.sqrt(pp * (1 - pp) / n) * 100
                d = pct(m, n) - overall
                if abs(d) > 0.5 and abs(d) > 3 * se: dev.append(p)
            mb_rows.append([S, ctx, rd, overall, tn, first5, last5, len(dev),
                            (",".join(str(x) for x in dev[:20]) if dev else "none")])
    else:
        log("%s: 缺少 %s" % (S, mb))
    log("%s: 完成（位点 %d）" % (S, len(sites)))

fsite.close()

# ---------------------- 5. 写汇总表 ----------------------------------
def write(name, cols, rows):
    with open(os.path.join(OUT, name), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows: fh.write("\t".join(fmt(x) for x in r) + "\n")

scol = ["sample", "subspecies", "rho_CHH"]
for ctx in ("CpG", "CHG", "CHH"): scol += [ctx + "_pct", ctx + "_calls"]
scol += ["lambda_CG", "lambda_CHG", "lambda_CHH"]
for k in ("clean", "flagged", "low_retention", "shared_NUMT_2a", "both_refs_clean", "plus_strand", "minus_strand"):
    scol += ["CpG_" + k + "_pct", "CpG_" + k + "_calls"]
scol += ["CHH_clean_pct"]
for ctx in ("CpG", "CHH"):
    scol += [ctx + "_sites_tested", ctx + "_sites_methylated_bb", ctx + "_sites_methylated_binom"]
scol += ["CpG_net_excess_calls", "CpG_top10_share_of_excess"]
write("step2c_sample_summary.tsv", scol, sample_rows)
write("step2c_region_summary.tsv", ["sample", "subspecies", "feature", "CpG_meth", "CpG_calls", "CpG_pct",
      "CHH_meth", "CHH_calls", "CHH_pct", "CpG_minus_CHH_pp"], region_rows)
write("step2c_window_summary.tsv", ["sample", "subspecies", "start0", "end", "CpG_meth", "CpG_calls", "CpG_pct",
      "CHH_meth", "CHH_calls", "CHH_pct", "CpG_minus_CHH_pp", "retention", "shared_NUMT_2a"], window_rows)
write("step2c_mbias_summary.tsv", ["sample", "context", "read", "overall_pct", "calls", "first5_pct", "last5_pct",
      "n_deviating_positions", "deviating_positions"], mb_rows)
write("step2c_mbias_long.tsv", ["sample", "context", "read", "position", "meth", "unmeth", "pct"], mb_long)
# 两个参考共有的 CpG：供第 2d 步亚种比较
done = [r[0] for r in sample_rows]
rows = []
for (c0, strand) in sorted(shared_matrix):
    d = shared_matrix[(c0, strand)]
    r = [c0 + 1, strand, feature_of(c0)]
    for S in done:
        m, n = d.get(S, (0, 0)); r += [m, n]
    rows.append(r)
cols = ["cpg_pos1", "strand", "feature"]
for S in done: cols += [S + "_meth", S + "_depth"]
write("step2c_shared_cpg_matrix.tsv", cols, rows)

# ---------------------- 6. 简要报告 ----------------------------------
with open(os.path.join(OUT, "step2c_report.txt"), "w") as fh:
    fh.write("样本\tCpG%\tCHH%\tlambdaCG%\tCpG干净%\t检验CpG位点\t甲基化(bb)\t甲基化(二项)\t检验CHH位点\tCHH假阳性(bb)\tCHH假阳性(二项)\trho\n")
    ci = {c: i for i, c in enumerate(scol)}
    for r in sample_rows:
        fh.write("\t".join(fmt(r[ci[c]], 3) for c in ["sample", "CpG_pct", "CHH_pct", "lambda_CG", "CpG_clean_pct",
                 "CpG_sites_tested", "CpG_sites_methylated_bb", "CpG_sites_methylated_binom",
                 "CHH_sites_tested", "CHH_sites_methylated_bb", "CHH_sites_methylated_binom", "rho_CHH"]) + "\n")
log(open(os.path.join(OUT, "step2c_report.txt")).read())
if failed:
    log("未完成样本: " + " ".join(failed)); sys.exit(2)
log("全部完成。请发送 %s 目录下的全部文件" % OUT)
