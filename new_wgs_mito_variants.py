#!/usr/bin/env python3
"""
重测序（WGS）线粒体变异、异质性与 NUMT 区段汇总（只用 Python 标准库，3.6+）。

输入（由 step_wgs_mito.sh 生成）：
  --a     仅线粒体参考比对的等位基因计数（bcftools query: POS REF ALT AD ADF ADR）
  --c     合并参考（核 + 线粒体）比对后留在线粒体上的等位基因计数（同上）
  --arot  仅线粒体旋转参考（起点移到 SHIFT+1）比对的等位基因计数，用于线性参考两端
  --depth samtools depth -a 输出：CHR POS depth_A depth_C
输出：
  <prefix>_sites.tsv          所有通过阈值的变异位点（纯质 / 异质性 / 插入缺失）及 NUMT 标记
  <prefix>_consensus.vcf      用于 bcftools consensus 的主等位基因变异
  <prefix>_windows.tsv        每 WIN bp 窗口的 A / C 深度与保留率
  <prefix>_summary.tsv        一行汇总
"""

import os
# 根目录：用环境变量覆盖，不必改脚本本体
WORK_ROOT = os.environ.get("WORK_ROOT", os.path.expanduser("~/takin_work"))
GENOME_ROOT = os.environ.get("GENOME_ROOT", os.path.expanduser("~/takin_genome"))
import argparse, gzip, statistics


def opn(p):
    return gzip.open(p, "rt") if p.endswith(".gz") else open(p)


def ints(x):
    return [int(v) if v not in (".", "") else 0 for v in x.split(",")]


def read_counts(path, L=None, shift=None):
    """返回 {pos: {"snv": {allele: (n, nf, nr)}, "indel": [(ref, alt, n, nf, nr, tot)]}}"""
    out = {}
    with opn(path) as fh:
        for line in fh:
            if not line.strip() or line.startswith("#"):
                continue
            f = line.rstrip("\n").split("\t")
            pos, ref, alt = int(f[0]), f[1].upper(), f[2].upper()
            ad, adf, adr = ints(f[3]), ints(f[4]), ints(f[5])
            alleles = [ref] + alt.split(",")
            if shift is not None:                      # 旋转坐标 → 原坐标
                pos = (pos - 1 + shift) % L + 1
            rec = out.setdefault(pos, {"snv": {}, "indel": []})
            is_indel = any(len(a) != len(ref) for a in alleles if a not in ("<*>", "*"))
            if is_indel:
                tot = sum(ad)
                for i, a in enumerate(alleles[1:], 1):
                    if a in ("<*>", "*") or i >= len(ad):
                        continue
                    rec["indel"].append((ref, a, ad[i], adf[i], adr[i], tot))
            else:
                for i, a in enumerate(alleles):
                    if a in ("<*>", "*") or i >= len(ad) or len(a) != 1:
                        continue
                    n0, f0, r0 = rec["snv"].get(a, (0, 0, 0))
                    rec["snv"][a] = (n0 + ad[i], f0 + adf[i], r0 + adr[i])
    return out


def snv_stats(rec, ref):
    """主等位、次等位、深度、各链计数。"""
    al = sorted(rec["snv"].items(), key=lambda kv: -kv[1][0])
    dp = sum(v[0] for _, v in al)
    if dp == 0:
        return None
    major = al[0]
    minor = al[1] if len(al) > 1 else (None, (0, 0, 0))
    dpf = sum(v[1] for _, v in al); dpr = sum(v[2] for _, v in al)
    return dict(dp=dp, dpf=dpf, dpr=dpr, ref=ref,
                major=major[0], major_af=major[1][0] / dp,
                minor=minor[0], minor_n=minor[1][0], minor_f=minor[1][1], minor_r=minor[1][2],
                minor_af=minor[1][0] / dp,
                minor_af_f=(minor[1][1] / dpf if dpf else 0.0),
                minor_af_r=(minor[1][2] / dpr if dpr else 0.0))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", required=True)
    ap.add_argument("--a", required=True); ap.add_argument("--c", required=True)
    ap.add_argument("--arot", required=True); ap.add_argument("--depth", required=True)
    ap.add_argument("--chrom", required=True); ap.add_argument("--length", type=int, required=True)
    ap.add_argument("--shift", type=int, required=True)
    ap.add_argument("--ref-fasta", required=True)
    ap.add_argument("--total-pairs", type=int, required=True, help="比对的全部 read 对数")
    ap.add_argument("--a-all", type=int, required=True, help="A 中比对上线粒体的 read1 数（含重复）")
    ap.add_argument("--a-pairs", type=int, required=True, help="A 中 MAPQ≥20、非重复的 read1 数")
    ap.add_argument("--c-pairs", type=int, required=True, help="C 中留在线粒体、MAPQ≥20、非重复的 read1 数")
    ap.add_argument("--c-ambig", type=int, required=True, help="C 中在线粒体上但 MAPQ<20 的 read1 数")
    ap.add_argument("--c-nuclear", type=int, required=True, help="C 中比对到核基因组、MAPQ≥20 的 read1 数")
    ap.add_argument("--genome-size", type=int, required=True, help="核基因组总长度 (bp)")
    ap.add_argument("--out-prefix", required=True)
    ap.add_argument("--edge", type=int, default=300)
    ap.add_argument("--win", type=int, default=100)
    ap.add_argument("--min-dp", type=int, default=500)
    ap.add_argument("--min-het-af", type=float, default=0.02)
    ap.add_argument("--min-het-af-indel", type=float, default=0.10)
    ap.add_argument("--min-alt", type=int, default=10)
    ap.add_argument("--min-strand", type=int, default=3)
    ap.add_argument("--min-dp-consensus", type=int, default=20)
    a = ap.parse_args()
    L, S = a.length, a.shift

    seq = "".join(l.strip() for l in open(a.ref_fasta) if not l.startswith(">")).upper()
    assert len(seq) == L, f"参考长度 {len(seq)} ≠ {L}"

    A = read_counts(a.a); C = read_counts(a.c); R = read_counts(a.arot, L, S)
    edge = lambda p: p <= a.edge or p > L - a.edge

    # ---- 深度与窗口 ----
    dA, dC = [0] * (L + 1), [0] * (L + 1)
    with opn(a.depth) as fh:
        for line in fh:
            f = line.split("\t")
            if f[0] != a.chrom:
                continue
            p = int(f[1]); dA[p] = int(f[2]); dC[p] = int(f[3])
    medA = statistics.median(dA[1:]); medC = statistics.median(dC[1:])
    with open(a.out_prefix + "_windows.tsv", "w") as w:
        w.write("start\tend\tmean_depth_A\tmean_depth_C\tretained\tedge\n")
        low = 0
        for s in range(1, L + 1, a.win):
            e = min(s + a.win - 1, L)
            ma = sum(dA[s:e + 1]) / (e - s + 1); mc = sum(dC[s:e + 1]) / (e - s + 1)
            ret = mc / ma if ma > 0 else float("nan")
            isedge = edge(s) or edge(e)
            if not isedge and ma > 0 and ret < 0.9:
                low += 1
            w.write(f"{s}\t{e}\t{ma:.1f}\t{mc:.1f}\t{ret:.3f}\t{int(isedge)}\n")

    # ---- 逐位点 ----
    sites, cons = [], []
    n_hom = n_het = n_het_numt = n_indel = n_numt_only = 0
    for p in range(1, L + 1):
        ref = seq[p - 1]
        use_rot = edge(p)
        prim = R.get(p) if use_rot else C.get(p)      # 判定用的计数：两端用旋转参考，其余用合并参考
        src = "A_rot" if use_rot else "C"
        sa = snv_stats(A[p], ref) if p in A else None
        sc = snv_stats(prim, ref) if prim else None
        # 线粒体与 NUMT 几乎相同的区段，合并参考中 MAPQ≥20 的 reads 很少；深度不足时退回仅线粒体比对，并标记
        if not use_rot and (sc is None or sc["dp"] < a.min_dp) and sa and sa["dp"] >= a.min_dp:
            prim, src = A[p], "A_lowC"
        if prim is None:
            continue
        sp = snv_stats(prim, ref)
        sr = snv_stats(R[p], ref) if p in R else None
        if sp is None:
            continue
        # 纯质（主等位 ≠ 参考）
        cls = []
        if sp["major"] != ref and sp["dp"] >= a.min_dp_consensus and sp["major_af"] >= 0.5:
            cls.append("major_variant"); n_hom += 1
            cons.append((p, ref, sp["major"], sp["major_af"]))
        # 异质性（次等位）
        het = (sp["dp"] >= a.min_dp and sp["minor_af"] >= a.min_het_af and sp["minor_n"] >= a.min_alt
               and sp["minor_f"] >= a.min_strand and sp["minor_r"] >= a.min_strand
               and min(sp["minor_af_f"], sp["minor_af_r"]) >= a.min_het_af / 2)
        flag = []
        if het:
            cls.append("heteroplasmy"); n_het += 1
        if use_rot:
            flag.append("edge_rotated_ref_no_NUMT_check")
        if src == "A_lowC":
            flag.append("low_depth_in_combined_ref")
        # NUMT 标记：仅线粒体比对（A）中的次等位，在合并参考（C）中频率明显下降或消失
        #   → 该次等位来自被核基因组"收走"的 NUMT reads
        a_minor_af = float("nan")
        if sa and src == "C" and sa["dp"] >= a.min_dp and sa["minor"]:
            a_minor_af = sa["minor_af"]
            c_n = prim["snv"].get(sa["minor"], (0, 0, 0))[0]
            c_af = c_n / sp["dp"]
            if a_minor_af >= a.min_het_af and sa["minor_n"] >= a.min_alt and (c_af < a.min_het_af or a_minor_af >= 2 * c_af):
                flag.append("NUMT_driven")
                if het and sp["minor"] == sa["minor"]:
                    n_het_numt += 1
                elif not het:
                    cls.append("A_only_minor_allele"); n_numt_only += 1
        if not cls:
            continue
        sites.append(dict(pos=p, type="SNV", cls=",".join(cls), ref=ref, major=sp["major"],
                          major_af=sp["major_af"], minor=sp["minor"] or ".", minor_af=sp["minor_af"],
                          minor_fwd=sp["minor_f"], minor_rev=sp["minor_r"], depth=sp["dp"],
                          depth_A=(sa["dp"] if sa else 0), minor_A=((sa["minor"] or ".") if sa else "."), minor_af_A=a_minor_af,
                          depth_rot=(sr["dp"] if sr else 0), source=src,
                          flags=",".join(flag) or "."))

    # 插入缺失
    for p in range(1, L + 1):
        use_rot = edge(p)
        prim = R.get(p) if use_rot else C.get(p)
        if not prim:
            continue
        for ref, alt, n, nf, nr, tot in prim["indel"]:
            if tot == 0:
                continue
            af = n / tot
            cls = []
            if af >= 0.5 and tot >= a.min_dp_consensus:
                cls.append("major_variant"); cons.append((p, ref, alt, af)); n_indel += 1
            elif af >= a.min_het_af_indel and tot >= a.min_dp and n >= a.min_alt and nf >= a.min_strand and nr >= a.min_strand:
                cls.append("indel_heteroplasmy_lowconf")
            if not cls:
                continue
            sites.append(dict(pos=p, type="INDEL", cls=",".join(cls), ref=ref, major=(alt if af >= 0.5 else ref),
                              major_af=max(af, 1 - af), minor=(ref if af >= 0.5 else alt), minor_af=min(af, 1 - af),
                              minor_fwd=nf, minor_rev=nr, depth=tot, depth_A=0, minor_A=".", minor_af_A=float("nan"),
                              depth_rot=0, source=("A_rot" if use_rot else "C"),
                              flags=("edge_rotated_ref_no_NUMT_check" if use_rot else "homopolymer_check_needed")))

    cols = ["pos", "type", "cls", "ref", "major", "major_af", "minor", "minor_af", "minor_fwd", "minor_rev",
            "depth", "depth_A", "minor_A", "minor_af_A", "depth_rot", "source", "flags"]
    sites.sort(key=lambda d: (d["pos"], d["type"]))
    with open(a.out_prefix + "_sites.tsv", "w") as w:
        w.write("\t".join(cols) + "\n")
        for d in sites:
            w.write("\t".join(f"{d[c]:.4f}" if isinstance(d[c], float) else str(d[c]) for c in cols) + "\n")

    # 一致序列 VCF：去掉相互重叠的变异（保留频率高的）
    cons.sort()
    kept = []
    for v in cons:
        if kept:
            q = kept[-1]
            if v[0] <= q[0] + len(q[1]) - 1:
                if v[3] > q[3]:
                    kept[-1] = v
                continue
        kept.append(v)
    with open(a.out_prefix + "_consensus.vcf", "w") as w:
        w.write("##fileformat=VCFv4.2\n")
        w.write(f"##contig=<ID={a.chrom},length={L}>\n")
        w.write("##INFO=<ID=AF,Number=1,Type=Float,Description=\"Major allele frequency\">\n")
        w.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n")
        for p, ref, alt, af in kept:
            w.write(f"{a.chrom}\t{p}\t.\t{ref}\t{alt}\t.\tPASS\tAF={af:.4f}\n")

    T = a.total_pairs
    cn = 2 * (a.a_all / L) / ((T - a.a_all) / a.genome_size) if T > a.a_all else float("nan")
    hdr = ["sample", "total_pairs", "A_mito_pairs_all", "A_mito_pair_pct", "mtDNA_CN_est",
           "A_mito_pairs_dedup", "C_mito_pairs", "C_retained_pct", "C_ambiguous_pct", "C_to_nuclear_pct",
           "median_depth_A", "median_depth_C", "n_major_SNV", "n_major_INDEL", "n_heteroplasmy",
           "n_heteroplasmy_NUMT_flag", "n_A_only_minor_allele", "n_windows_retained_lt0.9", "n_consensus_variants"]
    pc = lambda x: f"{100 * x / a.a_pairs:.1f}" if a.a_pairs else "NA"
    row = [a.sample, T, a.a_all, f"{100 * a.a_all / T:.4f}", f"{cn:.1f}",
           a.a_pairs, a.c_pairs, pc(a.c_pairs), pc(a.c_ambig), pc(a.c_nuclear),
           f"{medA:.0f}", f"{medC:.0f}", n_hom, n_indel, n_het, n_het_numt, n_numt_only, low, len(kept)]
    with open(a.out_prefix + "_summary.tsv", "w") as w:
        w.write("\t".join(hdr) + "\n" + "\t".join(map(str, row)) + "\n")
    print("\t".join(map(str, row)))


if __name__ == "__main__":
    main()
