#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
第 2f 步（比较部分）：线粒体 arm C 去重与不去重的比较（只用标准库，兼容 Python 3.9）

由 step2f_nodedup_compare.sh 在提取和第 2c 步重跑完成后调用，也可以单独运行：
  conda activate bismark
  python3 step2f_dedup_compare.py > step2f_compare.log 2>&1

输入（只读）：
  去重：  ${OUTROOT}/<样本>/<样本>_C_mito.deduplicated.bam
          ${OUTROOT}/<样本>/<样本>_C_mito.deduplicated.CX_report.txt.gz
          ${OUTROOT}/step2c/step2c_sample_summary.tsv、step2c_site_tests.tsv.gz
  不去重：${OUTROOT}/<样本>/<样本>_C_mito_pe.bam
          ${F}/<样本>/<样本>_C_mito.nodedup.CX_report.txt.gz
          ${F}/view/step2c/step2c_sample_summary.tsv、step2c_site_tests.tsv.gz
输出：${F}/compare/ 下 5 个 tsv 和 step2f_report.txt

内容：
  1. 重复结构：观测重复率，以及"假如完全没有 PCR 重复、只因片段坐标偶然相同"会被去掉的比例
     （期望假重复率）。观测值远高于期望值，说明去掉的主要是真正的 PCR 重复。
  2. 整体甲基化水平：CpG/CHG/CHH 和 CpG − CHH，去重与不去重并列。
  3. 位点一致性：两套结果中深度 >= MIN_DEPTH 的位点，甲基化水平差值的均值、SD、95% 一致性界限。
  4. 第 2c 步结果：过度离散 rho、甲基化位点数、CHH 假阳性数，以及甲基化位点集合的重叠。
"""

import os
# 根目录：用环境变量覆盖，不必改脚本本体
WORK_ROOT = os.environ.get("WORK_ROOT", os.path.expanduser("~/takin_work"))
GENOME_ROOT = os.environ.get("GENOME_ROOT", os.path.expanduser("~/takin_genome"))
import gzip, math, os, re, subprocess, sys
from collections import Counter, defaultdict

# ---------------------- 1. 配置（只改这里） --------------------------
OUTROOT = WORK_ROOT + "/Mito_full_v2"
F = os.path.join(OUTROOT, "step2f_nodedup")
SAMPLES = ["DZD02", "DZD_P", "HWQ_5", "XZ_LN", "YX_LN"]
MIN_DEPTH = 10          # 位点一致性只用两套结果深度都 >= 此值的位点
DIFF_PP = 1.0           # 统计 |差值| 超过此值（百分点）的位点数
BIN = 100               # 期望假重复率（平滑模型）的起点分箱宽度
SAMTOOLS = os.environ.get("SAMTOOLS", "samtools")
OUT = os.path.join(F, "compare")


def log(*a):
    print(*a)
    sys.stdout.flush()


# ---------------------- 2. 工具函数 ----------------------------------
def samtools_lines(args):
    p = subprocess.Popen([SAMTOOLS] + args, stdout=subprocess.PIPE, universal_newlines=True)
    for line in p.stdout:
        yield line
    p.stdout.close()
    if p.wait() != 0:
        raise RuntimeError("samtools %s 失败" % " ".join(args))


def ref_length(header_lines):
    for line in header_lines:
        if line.startswith("@SQ"):
            for f in line.rstrip("\n").split("\t"):
                if f.startswith("LN:"):
                    return int(f[3:])
    raise RuntimeError("BAM 头中没有 @SQ LN")


def fragment_keys(sam_lines):
    """Bismark 双端 BAM 的 read 1 记录 → Counter{(链, 片段起点, 片段长度): 次数}, read 对数
    链 = XR/XG 组合（OT = CT/CT，OB = CT/GA）；与 deduplicate_bismark 的双端判定
    （链、read 1 起点、read 2 终点）等价。"""
    keys = Counter()
    n = 0
    for line in sam_lines:
        if line.startswith("@"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 11 or not int(f[1]) & 64:
            continue
        pos, pnext, tlen = int(f[3]), int(f[7]), abs(int(f[8]))
        xr = xg = "NA"
        for t in f[11:]:
            if t.startswith("XR:Z:"):
                xr = t[5:]
            elif t.startswith("XG:Z:"):
                xg = t[5:]
        start = min(pos, pnext) if pnext > 0 else pos
        keys[(xr + "/" + xg, start, tlen)] += 1
        n += 1
    return keys, n


def expected_false_dup(keys, n_total, L, binw=None):
    """假设 n_total 对 reads 全是独立分子（没有 PCR 重复），按坐标去重会去掉的期望比例（%）。
    片段的链、起点、长度按观测的唯一片段分布独立抽取；
    每个坐标槽的期望分子数 a，期望不同坐标数 = Σ (1 − e^(−a))。
    binw=None：起点用逐位点经验分布（含抽样噪声，偏高）；binw=整数：起点按该宽度分箱平滑（偏低）。"""
    by_s_start = defaultdict(Counter)
    by_s_len = defaultdict(Counter)
    for (s, st, ln) in keys:
        by_s_start[s][st] += 1
        by_s_len[s][ln] += 1
    U = float(len(keys))
    E = 0.0
    for s in by_s_start:
        Us = float(sum(by_s_start[s].values()))
        ps = Us / U
        groups = Counter()          # (位点数, p_x) → 出现次数
        if binw is None:
            for c, k in Counter(by_s_start[s].values()).items():
                groups[(1, c / Us)] += k
        else:
            bc = Counter()
            for st, c in by_s_start[s].items():
                bc[(st - 1) // binw] += c
            for b, c in bc.items():
                w = min(binw, L - b * binw) if L > b * binw else binw
                groups[(w, c / Us / w)] += 1
        pl = [c / Us for c in by_s_len[s].values()]
        for (w, px), k in groups.items():
            a = n_total * ps * px
            E += k * w * sum(-math.expm1(-a * p) for p in pl)
    return 100.0 * (1.0 - E / n_total)


def read_cx(path):
    d = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            if len(f) < 6:
                continue
            m, u = int(f[3]), int(f[4])
            if m + u:
                d[(f[0], int(f[1]), f[2])] = (f[5], m, u)
    return d


def global_levels(cx):
    t = defaultdict(lambda: [0, 0])
    for (c, m, u) in cx.values():
        t[c][0] += m
        t[c][1] += u
    return {c: (v[0], v[1], 100.0 * v[0] / (v[0] + v[1])) for c, v in t.items()}


def mean_sd(x):
    n = len(x)
    if n == 0:
        return float("nan"), float("nan")
    m = sum(x) / n
    sd = math.sqrt(sum((v - m) ** 2 for v in x) / (n - 1)) if n > 1 else float("nan")
    return m, sd


def pearson(x, y):
    n = len(x)
    if n < 3:
        return float("nan")
    mx, my = sum(x) / n, sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    return sxy / math.sqrt(sxx * syy) if sxx > 0 and syy > 0 else float("nan")


def median(x):
    s = sorted(x)
    n = len(s)
    if n == 0:
        return float("nan")
    return s[n // 2] if n % 2 else 0.5 * (s[n // 2 - 1] + s[n // 2])


def concordance(dd, dn, ctx):
    xs, ys, ratios = [], [], []
    missing = shallower = 0
    for k, (c, m, u) in dd.items():
        if c != ctx:
            continue
        if k not in dn:
            missing += 1
            continue
        _, m2, u2 = dn[k]
        if m2 + u2 < m + u:
            shallower += 1
        if m + u < MIN_DEPTH or m2 + u2 < MIN_DEPTH:
            continue
        xs.append(100.0 * m / (m + u))
        ys.append(100.0 * m2 / (m2 + u2))
        ratios.append((m2 + u2) / float(m + u))
    diffs = [b - a for a, b in zip(xs, ys)]
    md, sd = mean_sd(diffs)
    return {"n_sites": len(xs), "median_depth_ratio": median(ratios), "pearson_r": pearson(xs, ys),
            "mean_diff_pp": md, "sd_diff_pp": sd, "loa_lo_pp": md - 1.96 * sd, "loa_hi_pp": md + 1.96 * sd,
            "n_absdiff_gt_%gpp" % DIFF_PP: sum(1 for v in diffs if abs(v) > DIFF_PP),
            "max_absdiff_pp": max([abs(v) for v in diffs] or [float("nan")]),
            "dedup_sites_missing_in_nodedup": missing, "sites_nodedup_shallower": shallower}


def read_tsv(path, opener=open):
    with opener(path, "rt") as fh:
        hdr = fh.readline().rstrip("\n").split("\t")
        return [dict(zip(hdr, l.rstrip("\n").split("\t"))) for l in fh if l.strip()]


def fnum(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return float("nan")


def fmt(v):
    if isinstance(v, float):
        return "NA" if v != v else "%.4f" % v
    return str(v)


def write_tsv(name, rows, cols):
    with open(os.path.join(OUT, name), "w") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join(fmt(r.get(c, "NA")) for c in cols) + "\n")


def bismark_dup_pct(logf):
    if not os.path.exists(logf):
        return float("nan")
    m = re.search(r"duplicated alignments removed:\s*\d+\s*\(([\d.]+)%", open(logf).read())
    return float(m.group(1)) if m else float("nan")


# ---------------------- 3. 主流程 ------------------------------------
def main():
    os.makedirs(OUT, exist_ok=True)
    dup_rows, lev_rows, con_rows, s2c_rows, ovl_rows = [], [], [], [], []
    failed = []
    for S in SAMPLES:
        pe = os.path.join(OUTROOT, S, S + "_C_mito_pe.bam")
        dd_bam = os.path.join(OUTROOT, S, S + "_C_mito.deduplicated.bam")
        cx_d = os.path.join(OUTROOT, S, S + "_C_mito.deduplicated.CX_report.txt.gz")
        cx_n = os.path.join(F, S, S + "_C_mito.nodedup.CX_report.txt.gz")
        miss = [p for p in (pe, dd_bam, cx_d, cx_n) if not os.path.exists(p)]
        if miss:
            log("%s: 缺少 %s，跳过" % (S, ", ".join(miss)))
            failed.append(S)
            continue
        log("%s: 重复结构" % S)
        L = ref_length(samtools_lines(["view", "-H", pe]))
        keys, n = fragment_keys(samtools_lines(["view", "-f", "64", pe]))
        n_dd = int(next(samtools_lines(["view", "-c", "-f", "64", dd_bam])).strip())
        dup_rows.append({
            "sample": S, "ref_len": L, "pairs_nodedup": n, "pairs_dedup": n_dd,
            "dup_pct_bismark_log": bismark_dup_pct(os.path.join(OUTROOT, S, S + "_C_mito.dedup.log")),
            "dup_pct_from_bams": 100.0 * (1 - n_dd / float(n)),
            "dup_pct_fragment_key": 100.0 * (1 - len(keys) / float(n)),
            "n_strands": len(set(k[0] for k in keys)),
            "distinct_fragment_lengths": len(set(k[2] for k in keys)),
            "expected_false_dup_pct_smoothed": expected_false_dup(keys, n, L, BIN),
            "expected_false_dup_pct_perpos": expected_false_dup(keys, n, L, None),
            "max_copies_one_fragment": max(keys.values()),
        })
        log("%s: 甲基化水平和位点一致性" % S)
        dd, dn = read_cx(cx_d), read_cx(cx_n)
        gd, gn = global_levels(dd), global_levels(dn)
        row = {"sample": S}
        for c in ("CG", "CHG", "CHH"):
            row[c + "_dedup"] = gd.get(c, (0, 0, float("nan")))[2]
            row[c + "_nodedup"] = gn.get(c, (0, 0, float("nan")))[2]
            row[c + "_calls_dedup"] = sum(gd.get(c, (0, 0, 0))[:2])
            row[c + "_calls_nodedup"] = sum(gn.get(c, (0, 0, 0))[:2])
        row["CG_minus_CHH_dedup"] = row["CG_dedup"] - row["CHH_dedup"]
        row["CG_minus_CHH_nodedup"] = row["CG_nodedup"] - row["CHH_nodedup"]
        row["CG_minus_CHH_change"] = row["CG_minus_CHH_nodedup"] - row["CG_minus_CHH_dedup"]
        lev_rows.append(row)
        for c in ("CG", "CHH"):
            r = concordance(dd, dn, c)
            r.update({"sample": S, "context": c})
            con_rows.append(r)
    if failed:
        log("以下样本未完成比较: %s" % " ".join(failed))

    # 第 2c 步结果
    s2c_d = os.path.join(OUTROOT, "step2c")
    s2c_n = os.path.join(F, "view", "step2c")
    sd_f, sn_f = os.path.join(s2c_d, "step2c_sample_summary.tsv"), os.path.join(s2c_n, "step2c_sample_summary.tsv")
    if os.path.exists(sd_f) and os.path.exists(sn_f):
        A = {r["sample"]: r for r in read_tsv(sd_f)}
        B = {r["sample"]: r for r in read_tsv(sn_f)}
        mets = ["rho_CHH", "CpG_pct", "CpG_clean_pct", "CHH_pct", "CHH_clean_pct", "CpG_sites_tested",
                "CpG_sites_methylated_bb", "CpG_sites_methylated_binom", "CHH_sites_tested",
                "CHH_sites_methylated_bb", "CHH_sites_methylated_binom", "CpG_net_excess_calls"]
        for S in SAMPLES:
            if S not in A or S not in B:
                continue
            for m in mets + ["CpG_clean_minus_CHH_clean"]:
                if m == "CpG_clean_minus_CHH_clean":
                    a = fnum(A[S].get("CpG_clean_pct")) - fnum(A[S].get("CHH_clean_pct"))
                    b = fnum(B[S].get("CpG_clean_pct")) - fnum(B[S].get("CHH_clean_pct"))
                else:
                    a, b = fnum(A[S].get(m)), fnum(B[S].get(m))
                s2c_rows.append({"sample": S, "metric": m, "dedup": a, "nodedup": b, "change": b - a})
    else:
        log("警告: 缺少 %s 或 %s，不比较第 2c 步结果" % (sd_f, sn_f))

    st_d, st_n = os.path.join(s2c_d, "step2c_site_tests.tsv.gz"), os.path.join(s2c_n, "step2c_site_tests.tsv.gz")
    if os.path.exists(st_d) and os.path.exists(st_n):
        def meth_set(p):
            out = defaultdict(set)
            for r in read_tsv(p, gzip.open):
                if r.get("call") == "methylated":
                    out[(r["sample"], r["context"])].add((int(r["pos"]), r["strand"], r.get("flags", "")))
            return out
        md, mn = meth_set(st_d), meth_set(st_n)
        for S in SAMPLES:
            for c in ("CG", "CHG", "CHH"):
                a = {x[:2] for x in md.get((S, c), set())}
                b = {x[:2] for x in mn.get((S, c), set())}
                fl = {x[:2]: x[2] for x in md.get((S, c), set()) | mn.get((S, c), set())}
                ovl_rows.append({"sample": S, "context": c, "n_dedup": len(a), "n_nodedup": len(b),
                                 "n_both": len(a & b),
                                 "only_dedup": ";".join("%d%s[%s]" % (p, s, fl[(p, s)]) for p, s in sorted(a - b)) or "-",
                                 "only_nodedup": ";".join("%d%s[%s]" % (p, s, fl[(p, s)]) for p, s in sorted(b - a)) or "-"})

    write_tsv("dedup_structure.tsv", dup_rows,
              ["sample", "ref_len", "pairs_nodedup", "pairs_dedup", "dup_pct_bismark_log", "dup_pct_from_bams",
               "dup_pct_fragment_key", "expected_false_dup_pct_smoothed", "expected_false_dup_pct_perpos",
               "n_strands", "distinct_fragment_lengths", "max_copies_one_fragment"])
    lev_cols = ["sample"] + [c + s for c in ("CG", "CHG", "CHH") for s in ("_dedup", "_nodedup")] + \
               ["CG_minus_CHH_dedup", "CG_minus_CHH_nodedup", "CG_minus_CHH_change"] + \
               [c + s for c in ("CG", "CHH") for s in ("_calls_dedup", "_calls_nodedup")]
    write_tsv("global_levels.tsv", lev_rows, lev_cols)
    write_tsv("site_concordance.tsv", con_rows,
              ["sample", "context", "n_sites", "median_depth_ratio", "pearson_r", "mean_diff_pp", "sd_diff_pp",
               "loa_lo_pp", "loa_hi_pp", "n_absdiff_gt_%gpp" % DIFF_PP, "max_absdiff_pp",
               "dedup_sites_missing_in_nodedup", "sites_nodedup_shallower"])
    write_tsv("step2c_summary_compare.tsv", s2c_rows, ["sample", "metric", "dedup", "nodedup", "change"])
    write_tsv("methylated_site_overlap.tsv", ovl_rows,
              ["sample", "context", "n_dedup", "n_nodedup", "n_both", "only_dedup", "only_nodedup"])

    # 简要报告
    L = ["第 2f 步：去重与不去重比较", ""]
    L.append("样本\t重复率%(BAM)\t期望假重复率%(平滑/逐位点)\tCpG−CHH 去重\t不去重\t变化(百分点)")
    lv = {r["sample"]: r for r in lev_rows}
    for r in dup_rows:
        S = r["sample"]
        L.append("%s\t%.2f\t%.2f / %.2f\t%.4f\t%.4f\t%+.4f" % (
            S, r["dup_pct_from_bams"], r["expected_false_dup_pct_smoothed"], r["expected_false_dup_pct_perpos"],
            lv[S]["CG_minus_CHH_dedup"], lv[S]["CG_minus_CHH_nodedup"], lv[S]["CG_minus_CHH_change"]))
    L.append("")
    L.append("位点一致性（深度 >= %d）：样本\t背景\t位点数\t平均差\t95%% 一致性界限" % MIN_DEPTH)
    for r in con_rows:
        L.append("  %s\t%s\t%d\t%+.4f\t%.3f, %.3f" % (r["sample"], r["context"], r["n_sites"], r["mean_diff_pp"],
                                                     r["loa_lo_pp"], r["loa_hi_pp"]))
    if s2c_rows:
        L.append("")
        L.append("第 2c 步：样本\t指标\t去重\t不去重")
        for r in s2c_rows:
            if r["metric"] in ("rho_CHH", "CpG_sites_methylated_bb", "CHH_sites_methylated_bb", "CpG_clean_minus_CHH_clean"):
                L.append("  %s\t%s\t%s\t%s" % (r["sample"], r["metric"], fmt(r["dedup"]), fmt(r["nodedup"])))
    if failed:
        L.append("")
        L.append("未完成: " + " ".join(failed))
    with open(os.path.join(OUT, "step2f_report.txt"), "w") as fh:
        fh.write("\n".join(L) + "\n")
    log("\n".join(L))
    log("全部完成。请发送 %s 目录下的全部文件" % OUT)
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
