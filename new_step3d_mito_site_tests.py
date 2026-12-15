#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
第 3d 步：线粒体逐位点甲基化检验 —— 每个样本以自己的组装线粒体为参考（只用标准库，兼容 Python 3.6+）
全流程只用 5 个样本自己的组装和注释，不涉及任何外部参考序列。

检验方法与第 2c 步相同（lambda 背景 + beta-二项，rho 由本样本干净 CHH 位点估计，按样本×序列背景做 BH）。
坐标与注释：
  1. 每个样本用自己的参考序列、长度（16581–16583 bp）和注释（第 3a 步的 <样本>_features.bed），
     位点表中 pos 是本样本参考上的坐标。
  2. 跨样本比较用 5 条组装的多序列比对列号 aln_pos（第 3a 步的 <样本>_alnmap.tsv）：
     位点表增加 aln_pos1 列；step3d_shared_cpg_matrix.tsv 只收 5 个样本中都是 CpG、
     且落在同一对比对列上的位点，按比对列排列，并给出各样本自己的坐标。
  3. 变异标记用第 3w 步（WGS 比对到各自组装）生成的 wgbs_mask.bed（样本坐标），必需。
  4. low_retention 用第 3c 步 window_retention_full.tsv（样本坐标）；
     low_retention_all5：该位点所在比对位置在 5 个样本中保留率都 < LOW_RET（共同的 NUMT 竞争区）。

输入（只读）：
  ${PREP_DIR}/refs_manifest.tsv 以及其中列出的 fasta、BED、alnmap
  ${OUTROOT}/<样本>/<样本>_C_mito.deduplicated.CX_report.txt.gz、.M-bias.txt
  ${OUTROOT}/window_retention_full.tsv
  WGS_MASK_BED：第 3w 步的 wgbs_mask.bed

运行：
  conda activate bismark
  cd ${WORK_ROOT}/PBS
  python3 step3d_mito_site_tests.py > step3d.log 2>&1
输出：${OUTROOT}/step3d/ 下的 *.tsv 和 step3d_report.txt
"""

import os
# 根目录：用环境变量覆盖，不必改脚本本体
WORK_ROOT = os.environ.get("WORK_ROOT", os.path.expanduser("~/takin_work"))
GENOME_ROOT = os.environ.get("GENOME_ROOT", os.path.expanduser("~/takin_genome"))
import gzip, math, os, sys, glob, re
from collections import defaultdict

# ---------------------- 1. 配置（只改这里） --------------------------
OUTROOT = WORK_ROOT + "/Mito_own_v3"
PREP_DIR = GENOME_ROOT + "/Takin_own_mito_refs/prep"
WGS_MASK_BED = WORK_ROOT + "/WGS_mito_own_v3/wgbs_mask.bed"   # 第 3w 步输出，必需
ALLOW_NO_WGS_MASK = False   # 只有在确实没有 WGS 时改为 True（此时不标注 variant）
SAMPLES = ["DZD02", "DZD_P", "HWQ_5", "XZ_LN", "YX_LN"]
GAOLIGONG = ["DZD02", "DZD_P", "HWQ_5"]           # 其余按不丹处理
MIN_DEPTH = 10
MIN_DIFF_PP = 1.0
FDR = 0.05
EDGE_BP = 300
LOW_RET = 0.9
WIN = 100
RHO_MIN_DEPTH = 20

# 第 1 步 lambda 对照的非转化率（%），来自 lambda_conversion_summary.tsv（100 - conv_*_pct）
LAMBDA_NONCONV_PCT = {
    "DZD02": {"CG": 0.444, "CHG": 0.532, "CHH": 0.567},
    "DZD_P": {"CG": 0.465, "CHG": 0.496, "CHH": 0.555},
    "HWQ_5": {"CG": 0.532, "CHG": 0.558, "CHH": 0.648},
    "XZ_LN": {"CG": 0.456, "CHG": 0.507, "CHH": 0.558},
    "YX_LN": {"CG": 0.487, "CHG": 0.512, "CHH": 0.556},
}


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

def read_fasta_file(path):
    """读入只有一条序列的 fasta 文件，返回 (序列名, 大写序列)"""
    name, seq = None, []
    with open(path) as fh:
        for line in fh:
            line = line.strip()
            if line.startswith(">"):
                if name is not None:
                    die("%s 中有多条序列" % path)
                name = line[1:].split()[0]
            elif line:
                seq.append(line.upper())
    if name is None: die("%s 不是 fasta" % path)
    return name, "".join(seq)

def prep_path(p):
    """manifest 中的路径；如果第 3a 步输出目录被移动过，按文件名在 PREP_DIR 中找"""
    if os.path.exists(p): return p
    q = os.path.join(PREP_DIR, os.path.basename(p.replace("\\", "/")))
    if os.path.exists(q): return q
    die("找不到 %s（也不在 %s 中）" % (p, PREP_DIR))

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


# ---------------------- 3. 读入参考、注释、比对列对照 -----------------
def read_manifest(path):
    out = {}
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) == len(hdr): out[f[0]] = dict(zip(hdr, f))
    return out

def read_bed(path):
    """返回 [(start0, end, name)]，0-based 半开区间，按起点排序"""
    rows = []
    with open(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track")): continue
            f = line.rstrip("\n").split("\t")
            rows.append((int(f[1]), int(f[2]), f[3]))
    return sorted(rows)

def read_alnmap(path, L):
    """样本 0-based 坐标 → 比对列 0-based（第 3a 步的 <样本>_alnmap.tsv）"""
    m = [None] * L
    with open(path) as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        if hdr[:3] != ["pos1", "base", "aln_pos1"]: die("%s 表头不对（应为第 3a 步新版输出）" % path)
        for line in fh:
            f = line.rstrip("\n").split("\t")
            m[int(f[0]) - 1] = int(f[2]) - 1
    if any(x is None for x in m): die("%s 不完整" % path)
    return m

def feature_of(pos0, feats):
    hit = [f[2] for f in feats if f[0] <= pos0 < f[1]]
    return ",".join(hit) if hit else "intergenic"

def read_mask(path):
    """第 3w 步的 wgbs_mask.bed：序列名 → [(start0, end, label)]"""
    out = defaultdict(list)
    with open(path) as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) >= 3: out[f[0]].append((int(f[1]), int(f[2]), f[3] if len(f) > 3 else "variant"))
    return out

for S in SAMPLES:
    if S not in LAMBDA_NONCONV_PCT: die("缺少 %s 的 lambda 背景" % S)
MAN = read_manifest(os.path.join(PREP_DIR, "refs_manifest.tsv"))
REF = {}          # S -> dict(name, seq, L, feats, amap, cg, cg_a, c2p)
for S in SAMPLES:
    if S not in MAN: die("refs_manifest.tsv 中没有 %s" % S)
    mf = MAN[S]
    name, seq = read_fasta_file(prep_path(mf["fasta"]))
    if name != mf["seqid"]: die("%s: fasta 序列名 %s 与 manifest %s 不符" % (S, name, mf["seqid"]))
    if len(seq) != int(mf["length"]): die("%s: fasta 长度与 manifest 不符" % S)
    feats = read_bed(prep_path(mf["bed"]))
    if "alnmap" not in mf: die("refs_manifest.tsv 没有 alnmap 列，请用新版第 3a 步重新生成")
    amap = read_alnmap(prep_path(mf["alnmap"]), len(seq))
    cg = set(i for i in range(len(seq) - 1) if seq[i:i + 2] == "CG")
    # 比对列上的 CpG：本样本 CpG 的两个碱基落在相邻两个比对列
    cg_a = {}
    for i in cg:
        if amap[i + 1] == amap[i] + 1: cg_a[amap[i]] = i
    REF[S] = dict(name=name, seq=seq, L=len(seq), feats=feats, amap=amap, cg=cg, cg_a=cg_a)
    log("%s: 参考 %s，%d bp，注释 %d 个，CpG %d（可放入比对列 %d）"
        % (S, name, len(seq), len(feats), len(cg), len(cg_a)))
NCOL = max(max(REF[S]["amap"]) for S in SAMPLES) + 1
for S in SAMPLES:                               # 比对列 → 本样本 0-based 坐标（空位列取左侧最近碱基）
    a = REF[S]["amap"]; c2p = [0] * NCOL; p = 0
    for c in range(NCOL):
        while p + 1 < len(a) and a[p + 1] <= c: p += 1
        c2p[c] = p
    REF[S]["c2p"] = c2p
# 5 个样本都是 CpG、且落在同一对比对列上的位点
CG_ALL_A = set.intersection(*[set(REF[S]["cg_a"]) for S in SAMPLES])
log("比对长度 %d 列；5 个样本共有的 CpG: %d" % (NCOL, len(CG_ALL_A)))

if os.path.exists(WGS_MASK_BED):
    MASK = read_mask(WGS_MASK_BED)
    VAR_SOURCE = "wgs_own"
    log("变异标记: 用 %s（样本坐标）" % WGS_MASK_BED)
    for S in SAMPLES:
        if REF[S]["name"] not in MASK: log("%s: wgbs_mask.bed 中没有 %s 的记录（该样本无变异）" % (S, REF[S]["name"]))
elif ALLOW_NO_WGS_MASK:
    MASK = {}
    VAR_SOURCE = "none"
    log("警告: 没有 %s，不标注 variant（ALLOW_NO_WGS_MASK = True）" % WGS_MASK_BED)
else:
    die("没有 %s，请先完成第 3w 步；确实没有 WGS 时把 ALLOW_NO_WGS_MASK 改为 True" % WGS_MASK_BED)

def is_variant(S, pos0):
    return in_intervals(pos0, MASK.get(REF[S]["name"], []))

def cpg_start0(pos1, strand):
    """CX report 中 CpG 胞嘧啶的位置 → CpG 二核苷酸起点（0-based）"""
    return pos1 - 1 if strand == "+" else pos1 - 2

# 窗口保留率（第 3c 步，样本坐标）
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

def low_ret_all(S, pos0):
    """该位置（经比对列）在 5 个样本中所在窗口的保留率都 < LOW_RET"""
    c = REF[S]["amap"][pos0]
    for T in SAMPLES:
        p = REF[T]["c2p"][c]
        r = ret.get(T, {}).get((p // WIN) * WIN)
        if r is None or r >= LOW_RET: return False
    return True

OUT = os.path.join(OUTROOT, "step3d"); os.makedirs(OUT, exist_ok=True)

# ---------------------- 4. 逐样本 ------------------------------------
site_cols = ["sample", "subspecies", "pos", "aln_pos1", "strand", "context", "trinuc", "meth", "unmeth", "depth",
             "meth_pct", "bg_pct", "diff_pp", "p_binom", "q_binom", "p_bb", "q_bb", "call",
             "feature", "window_start0", "window_retention", "cpg_start0", "cpg_aln_pos1", "cpg_in_all5", "flags"]
fsite = gzip.open(os.path.join(OUT, "step3d_site_tests.tsv.gz"), "wt")
fsite.write("\t".join(site_cols) + "\n")
sample_rows, region_rows, window_rows, mb_rows, mb_long = [], [], [], [], []
shared_matrix = defaultdict(dict)      # (比对列 cpg 起点 0-based, strand) -> sample -> (meth, depth, pos1, flags)
failed = []

for S in SAMPLES:
    sub = "Gaoligong" if S in GAOLIGONG else "Bhutan"
    R = REF[S]; L = R["L"]; seqS = R["seq"]; amap = R["amap"]; feats = R["feats"]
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
    if chroms != {R["name"]}:
        log("%s: CX report 中的序列名 %s 与参考 %s 不符，跳过" % (S, sorted(chroms), R["name"]))
        failed.append(S); continue
    if max(s[0] for s in sites) > L:
        log("%s: CX report 坐标超出参考长度 %d，跳过" % (S, L)); failed.append(S); continue
    lam = LAMBDA_NONCONV_PCT[S]

    # 标注
    for s in sites:
        pos1, strand, ctx = s[0], s[1], s[2]
        pos0 = pos1 - 1
        w0 = (pos0 // WIN) * WIN
        r = ret.get(S, {}).get(w0)
        flags = []
        if pos1 <= EDGE_BP or pos1 > L - EDGE_BP: flags.append("edge")
        if r is not None and r < LOW_RET: flags.append("low_retention")
        if low_ret_all(S, pos0): flags.append("low_retention_all5")
        if is_variant(S, pos0): flags.append("variant")
        c0 = cpg_start0(pos1, strand) if ctx == "CG" else None
        ct = amap[c0] if (c0 is not None and 0 <= c0 < L and R["cg_a"].get(amap[c0]) == c0) else None
        allr = (ct in CG_ALL_A) if c0 is not None else None
        s.extend([w0, r, c0, ct, allr, flags])
    # sanity：CG 位点应与本样本参考一致
    bad = sum(1 for s in sites if s[2] == "CG" and s[8] is not None and seqS[s[8]:s[8] + 2] != "CG")
    if bad:
        log("%s: 警告: %d 个 CG 位点与参考序列不符" % (S, bad))

    # 过度离散：用干净的 CHH 位点估计
    chh = [(s[4], s[4] + s[5]) for s in sites if s[2] == "CHH" and s[4] + s[5] >= RHO_MIN_DEPTH and not s[11]]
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
        pos1, strand, ctx, tri, m, u, w0, r, c0, ct, allr, flags = s
        n = m + u
        bg, pbn, qbn, pbb, qbb = res[i]
        mp = pct(m, n)
        diff = mp - bg if n > 0 else float("nan")
        call = "NA"
        if pbb is not None:
            call = "methylated" if (qbb < FDR and diff >= MIN_DIFF_PP) else "background"
        call_b = (pbn is not None and qbn < FDR and diff >= MIN_DIFF_PP)
        rp = amap[pos1 - 1]
        fsite.write("\t".join(fmt(x) for x in [S, sub, pos1, rp + 1, strand, ctx, tri, m, u, n,
                    mp, bg, diff, pbn, qbn, pbb, qbb, call, feature_of(pos1 - 1, feats), w0, r, c0, (None if ct is None else ct + 1),
                    ("NA" if allr is None else ("yes" if allr else "no")), (",".join(flags) if flags else "clean")]) + "\n")
        keys = [(ctx, "all"), (ctx, "clean" if not flags else "flagged")]
        if "low_retention" in flags: keys.append((ctx, "low_retention"))
        if "low_retention_all5" in flags: keys.append((ctx, "low_retention_all5"))
        if ctx == "CG" and allr: keys.append((ctx, "all_refs_clean" if not flags else "all_refs_flagged"))
        keys.append((ctx, "strand" + strand))
        for kk in keys:
            a = st[kk]; a[0] += m; a[1] += n
            if pbb is not None:
                a[2] += 1; a[3] += (call == "methylated"); a[4] += call_b
        if ctx == "CG" and n > 0:
            excess.append(m - n * bg / 100.0)
        if ctx == "CG" and allr and n > 0:
            shared_matrix[(ct, strand)][S] = (m, n, pos1, (",".join(flags) if flags else "clean"))
    # 窗口与区域汇总（CpG 和 CHH 合并计数）
    agg_w = defaultdict(lambda: [0, 0, 0, 0])
    agg_r = defaultdict(lambda: [0, 0, 0, 0])
    for s in sites:
        pos1, strand, ctx, tri, m, u, w0 = s[:7]
        if ctx not in ("CG", "CHH"): continue
        off = 0 if ctx == "CG" else 2
        for agg, key in ((agg_w, w0), (agg_r, feature_of(pos1 - 1, feats))):
            agg[key][off] += m; agg[key][off + 1] += m + u
    for w0 in sorted(agg_w):
        a = agg_w[w0]; r = ret.get(S, {}).get(w0)
        t0 = amap[w0] if w0 < L else None
        window_rows.append([S, sub, w0, min(w0 + WIN, L), (None if t0 is None else t0 + 1), a[0], a[1], pct(a[0], a[1]),
                            a[2], a[3], pct(a[2], a[3]),
                            pct(a[0], a[1]) - pct(a[2], a[3]) if a[1] and a[3] else float("nan"),
                            r, ("yes" if low_ret_all(S, min(w0 + WIN // 2, L - 1)) else "no")])
    seen = set()
    for f0, f1, nm in feats:
        if nm in seen: continue
        seen.add(nm)
        a = agg_r.get(nm)
        if not a: continue
        region_rows.append([S, sub, nm, a[0], a[1], pct(a[0], a[1]), a[2], a[3], pct(a[2], a[3]),
                            pct(a[0], a[1]) - pct(a[2], a[3]) if a[1] and a[3] else float("nan")])

    # 过量甲基化是否集中：最高 10 个 CpG 位点占全部正向过量的比例
    pos_ex = sorted([e for e in excess if e > 0], reverse=True)
    top10 = sum(pos_ex[:10]) / sum(pos_ex) if pos_ex else float("nan")
    net_ex = sum(excess)

    def g(ctx, k):
        return st.get((ctx, k), [0, 0, 0, 0, 0])
    row = [S, sub, R["name"], L, rho]
    for ctx in ("CG", "CHG", "CHH"):
        a = g(ctx, "all"); row += [pct(a[0], a[1]), a[1]]
    row += [lam["CG"], lam["CHG"], lam["CHH"]]
    for k in ("clean", "flagged", "low_retention", "low_retention_all5", "all_refs_clean", "strand+", "strand-"):
        a = g("CG", k); row += [pct(a[0], a[1]), a[1]]
    a = g("CHH", "clean"); row += [pct(a[0], a[1])]
    for ctx in ("CG", "CHH"):
        a = g(ctx, "all"); row += [a[2], a[3], a[4]]
    row += [net_ex, top10, VAR_SOURCE]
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

scol = ["sample", "subspecies", "mito_ref", "ref_length", "rho_CHH"]
for ctx in ("CpG", "CHG", "CHH"): scol += [ctx + "_pct", ctx + "_calls"]
scol += ["lambda_CG", "lambda_CHG", "lambda_CHH"]
for k in ("clean", "flagged", "low_retention", "low_retention_all5", "all_refs_clean", "plus_strand", "minus_strand"):
    scol += ["CpG_" + k + "_pct", "CpG_" + k + "_calls"]
scol += ["CHH_clean_pct"]
for ctx in ("CpG", "CHH"):
    scol += [ctx + "_sites_tested", ctx + "_sites_methylated_bb", ctx + "_sites_methylated_binom"]
scol += ["CpG_net_excess_calls", "CpG_top10_share_of_excess", "variant_flag_source"]
write("step3d_sample_summary.tsv", scol, sample_rows)
write("step3d_region_summary.tsv", ["sample", "subspecies", "feature", "CpG_meth", "CpG_calls", "CpG_pct",
      "CHH_meth", "CHH_calls", "CHH_pct", "CpG_minus_CHH_pp"], region_rows)
write("step3d_window_summary.tsv", ["sample", "subspecies", "start0", "end", "aln_start1", "CpG_meth", "CpG_calls", "CpG_pct",
      "CHH_meth", "CHH_calls", "CHH_pct", "CpG_minus_CHH_pp", "retention", "low_retention_all5"], window_rows)
write("step3d_mbias_summary.tsv", ["sample", "context", "read", "overall_pct", "calls", "first5_pct", "last5_pct",
      "n_deviating_positions", "deviating_positions"], mb_rows)
write("step3d_mbias_long.tsv", ["sample", "context", "read", "position", "meth", "unmeth", "pct"], mb_long)
# 5 个样本共有的 CpG，按比对列排列：供亚种 / 个体比较
done = [r[0] for r in sample_rows]
F0 = done[0] if done else None          # feature 列用第一个样本自己的注释名（与 region_summary 一致）
rows = []
for (ct, strand) in sorted(shared_matrix):
    d = shared_matrix[(ct, strand)]
    p0 = d[F0][2] - 1 if F0 in d else None
    r = [ct + 1, strand, (feature_of(p0, REF[F0]["feats"]) if p0 is not None else "NA")]
    anyflag = any(d[S][3] != "clean" for S in d)
    r.append("yes" if anyflag else "no")
    for S in done:
        m, n, p1, fl = d.get(S, (0, 0, None, "NA")); r += [p1, m, n, fl]
    rows.append(r)
cols = ["aln_cpg_pos1", "strand", "feature", "flagged_in_any"]
for S in done: cols += [S + "_pos", S + "_meth", S + "_depth", S + "_flags"]
write("step3d_shared_cpg_matrix.tsv", cols, rows)

# ---------------------- 6. 简要报告 ----------------------------------
with open(os.path.join(OUT, "step3d_report.txt"), "w") as fh:
    fh.write("变异标记来源: %s\n" % VAR_SOURCE)
    fh.write("5 个样本共有 CpG（比对列）: %d\n" % len(CG_ALL_A))
    fh.write("样本\tCpG%\tCHH%\tlambdaCG%\tCpG干净%\t检验CpG位点\t甲基化(bb)\t甲基化(二项)\t检验CHH位点\tCHH假阳性(bb)\tCHH假阳性(二项)\trho\n")
    ci = {c: i for i, c in enumerate(scol)}
    for r in sample_rows:
        fh.write("\t".join(fmt(r[ci[c]], 3) for c in ["sample", "CpG_pct", "CHH_pct", "lambda_CG", "CpG_clean_pct",
                 "CpG_sites_tested", "CpG_sites_methylated_bb", "CpG_sites_methylated_binom",
                 "CHH_sites_tested", "CHH_sites_methylated_bb", "CHH_sites_methylated_binom", "rho_CHH"]) + "\n")
log(open(os.path.join(OUT, "step3d_report.txt")).read())
if failed:
    log("未完成样本: " + " ".join(failed)); sys.exit(2)
log("全部完成。请发送 %s 目录下的全部文件" % OUT)
