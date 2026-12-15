#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
第 3a 步（准备）：只用 5 个样本自己的组装线粒体基因组和自己的注释，生成下游所需的参考、注释和跨样本坐标
只用标准库（bismark 环境自带的 Python 3 即可）。不使用任何外部参考序列。

做三件事：
  1. 注释检查与校正（只看本样本序列）
     每个 CDS 在本样本序列上翻译（脊椎动物线粒体密码，NCBI table 2），要求：
       起始密码子 ATG/ATA/ATT/ATC/GTG；无内部终止；末端为完整终止密码子（TAA/TAG/AGA/AGG）
       或不完整终止（长度除 3 余 1 时末位为 T，余 2 时末两位为 TA）。
     不通过的 CDS，在 ±MAX_SHIFT bp 内整体平移（长度不变），取 |平移| 最小的合格位置；找不到则报错退出。
     非 CDS 特征（tRNA、rRNA、OL、D-loop）无法用读框检查，默认跟随上游最近一个 CDS 的平移量
     （序列开头到第一个 CDS 之间为 0；伸到序列末端的特征终点保持在末端）。上下游 CDS 平移量不同的
     特征在 annotation_changes.tsv 中标为 boundary_uncertain（边界可能差 1–2 bp）。
     --noncds-shift none 时非 CDS 特征保持用户坐标。
  2. 5 个样本的多序列比对（以第一个 --sample 为锚做星形比对，插入列并入，所有样本平等占列）
     产生跨样本公共坐标 aln_pos（比对列号，1-based）。第 3d 步的跨样本 CpG 矩阵、第 3w 步的
     跨样本变异矩阵都用它。比对只在 5 条组装之间进行。
  3. 用比对检查 5 个样本的注释是否一致：同名特征的起止点应落在同一比对列。

输入：
  --sample   样本名=组装 fasta，可重复（序列名保持组装 fasta 原名，即 Bismark 输出中的染色体名）
  --bed      注释 BED（6 列：seqid start0 end name type strand），可给一个合并文件，也可每样本一个；
             按 seqid 对应到样本
输出（--outdir 下）：
  <样本>.fa                   参考序列（原序列名，大写，每行 60 bp）
  <样本>_features.bed / .gff3 校正后的注释（本样本坐标）
  <样本>_alnmap.tsv           pos1  base  aln_pos1
  own_mito_msa.fa             5 个样本的比对
  msa_variable_columns.tsv    样本间有差异的比对列（SNV / indel）及所在特征
  all_own_mito_features.bed   5 个样本合并的校正注释
  refs_manifest.tsv           sample seqid length md5 fasta bed alnmap —— 第 3b–3w 步都读它
  annotation_qc.tsv           用户注释（user）与校正后注释（final）的 CDS 检查
  annotation_changes.tsv      每个特征的用户坐标、最终坐标、平移量、方法、备注
  feature_alignment_check.tsv 同名特征在各样本中的比对列起止点

运行（先改下面"配置"中的 INPUT_DIR 等，然后不带参数直接运行）：
  python3 step3a_prepare_own_refs.py
  命令行参数 --sample / --bed / --outdir 仍可用，给出时覆盖配置。
  两两比对每对约 1 分钟，结果缓存在 <outdir>/.ops_cache。
"""

import os
# 根目录：用环境变量覆盖，不必改脚本本体
WORK_ROOT = os.environ.get("WORK_ROOT", os.path.expanduser("~/takin_work"))
GENOME_ROOT = os.environ.get("GENOME_ROOT", os.path.expanduser("~/takin_genome"))
import argparse, difflib, glob, hashlib, json, os, sys

# ---------------------- 配置（只改这里） ------------------------------
# 5 个组装 fasta 和注释 BED 所在目录；默认就是本脚本所在目录
#INPUT_DIR = os.path.dirname(os.path.abspath(__file__))
INPUT_DIR = WORK_ROOT + "/Mito_seq/"
# 样本名 → 组装 fasta 文件名（相对 INPUT_DIR，也可写绝对路径）。
# 文件名对不上时，会在 INPUT_DIR 及其下一级目录中自动查找 "<样本名>*Mito*.fa/.fasta/.fna"
# （样本名中的 _ 与 - 视为相同，如 YX_LN ↔ YX-LN）
SAMPLE_FASTA = [
    ("DZD02", "DZD02_Mito_16582.fasta"),
    ("DZD_P", "DZD_P_Mito_16583bp.fasta"),
    ("HWQ_5", "HWQ_5_Mito_16582bp.fasta"),
    ("XZ_LN", "XZ_LN_Mito_16581bp.fasta"),
    ("YX_LN", "YX-LN_Mito_16582bp.fasta"),
]
BED_FILES = ["all_mito_genes.bed"]                              # 相对 INPUT_DIR，也可写绝对路径
OUTDIR = GENOME_ROOT + "/Takin_own_mito_refs/prep"       # 第 3b–3w 步的 PREP_DIR 与此一致
MAX_SHIFT = 6
NONCDS_SHIFT = "upstream"                                       # upstream 或 none

# 脊椎动物线粒体遗传密码（NCBI table 2）
_B1 = "TTTTTTTTTTTTTTTTCCCCCCCCCCCCCCCCAAAAAAAAAAAAAAAAGGGGGGGGGGGGGGGG"
_B2 = "TTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGGTTTTCCCCAAAAGGGG"
_B3 = "TCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAGTCAG"
_AA = "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG"
CODON2AA = {a + b + c: _AA[i] for i, (a, b, c) in enumerate(zip(_B1, _B2, _B3))}
COMP = str.maketrans("ACGTN", "TGCAN")
CDS_TYPES = ("protein_coding", "CDS")


def die(msg):
    sys.stderr.write("错误: " + msg + "\n")
    sys.exit(1)


def read_fa(path):
    seqid, buf, n = None, [], 0
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            line = line.strip()
            if not line:
                continue
            if line.startswith(">"):
                n += 1
                if n > 1:
                    die("%s 中有多条序列" % path)
                seqid = line[1:].split()[0]
            else:
                buf.append(line)
    seq = "".join(buf).upper()
    bad = set(seq) - set("ACGTN")
    if bad:
        die("%s 含非 ACGTN 字符: %s" % (path, "".join(sorted(bad))))
    return seqid, seq


def read_bed(path):
    rows = []
    with open(path, encoding="utf-8") as fh:
        for line in fh:
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\r\n").split("\t")
            if len(f) < 6:
                die("%s 不是 6 列 BED: %s" % (path, line.strip()))
            rows.append((f[0], int(f[1]), int(f[2]), f[3], f[4], f[5]))
    return rows


def align_ops(ref, q):
    """全序列比对：先去掉公共首尾，中段用 difflib（autojunk=False），返回 opcode 列表。"""
    n, m = len(ref), len(q)
    p = 0
    while p < min(n, m) and ref[p] == q[p]:
        p += 1
    s = 0
    while s < min(n, m) - p and ref[n - 1 - s] == q[m - 1 - s]:
        s += 1
    sm = difflib.SequenceMatcher(None, ref[p:n - s], q[p:m - s], autojunk=False)
    ops = [("equal", 0, p, 0, p)] if p else []
    for tag, i1, i2, j1, j2 in sm.get_opcodes():
        ops.append((tag, i1 + p, i2 + p, j1 + p, j2 + p))
    if s:
        ops.append(("equal", n - s, n, m - s, m))
    return ops


def align_ops_cached(ref, q, cache_dir):
    key = hashlib.md5((ref + "|" + q).encode()).hexdigest()[:16]
    cp = os.path.join(cache_dir, "ops_%s.json" % key)
    if os.path.exists(cp):
        with open(cp, encoding="utf-8") as fh:
            return [tuple(x) for x in json.load(fh)]
    ops = align_ops(ref, q)
    os.makedirs(cache_dir, exist_ok=True)
    with open(cp + ".tmp", "w", encoding="utf-8") as fh:
        json.dump([list(x) for x in ops], fh)
    os.replace(cp + ".tmp", cp)
    return ops


def translate(s):
    return "".join(CODON2AA.get(s[i:i + 3], "X") for i in range(0, len(s) - 2, 3))


def cds_check(seq, s, e, strand):
    sub = seq[s:e]
    if strand == "-":
        sub = sub.translate(COMP)[::-1]
    p = translate(sub)
    internal = p[:-1].count("*") if p else 0
    return len(sub), len(sub) % 3, sub[:3], internal


STARTS = ("ATG", "ATA", "ATT", "ATC", "GTG")
STOPS = ("TAA", "TAG", "AGA", "AGG")


def orient(seq, s, e, strand):
    sub = seq[s:e]
    return sub.translate(COMP)[::-1] if strand == "-" else sub


def orf_check(seq, s, e, strand):
    """返回 (ok, 长度, mod3, 起始密码子, 末端, 内部终止数)"""
    if s < 0 or e > len(seq) or e - s < 6:
        return False, e - s, None, "", "", None
    sub = orient(seq, s, e, strand)
    L, m3, sc, ist = cds_check(seq, s, e, strand)
    tail = sub[-3:] if m3 == 0 else sub[-m3:]
    tail_ok = (tail in STOPS) if m3 == 0 else (tail == "TA"[:m3])
    return (ist == 0 and sc in STARTS and tail_ok), L, m3, sc, tail, ist


def star_msa(names, seqs, cache_dir):
    """以 names[0] 为锚的星形比对。返回 rows{S: 比对串}, colmap{S: [每个碱基的比对列 0-based]}"""
    A = seqs[names[0]]
    n = len(A)
    per = {}
    for S in names:
        q = seqs[S]
        at = [None] * n                       # 锚位置 i 上 S 的碱基（None = 缺失）
        ins = {}                              # 锚位置 i 之后插入的 S 碱基（i = -1 表示最前）
        ops = [("equal", 0, n, 0, n)] if S == names[0] else align_ops_cached(A, q, cache_dir)
        for tag, i1, i2, j1, j2 in ops:
            if tag in ("equal", "replace"):
                k = min(i2 - i1, j2 - j1)
                for t in range(k):
                    at[i1 + t] = j1 + t
                if j2 - j1 > k:
                    ins.setdefault(i2 - 1, []).extend(range(j1 + k, j2))
            elif tag == "insert":
                ins.setdefault(i1 - 1, []).extend(range(j1, j2))
        per[S] = (at, ins)
    W = {}
    for S in names:
        for i, js in per[S][1].items():
            W[i] = max(W.get(i, 0), len(js))
    rows = {S: [] for S in names}
    colmap = {S: [None] * len(seqs[S]) for S in names}
    col = 0

    def put_ins(i):
        nonlocal col
        w = W.get(i, 0)
        if not w:
            return
        for S in names:
            js = per[S][1].get(i, [])
            for t in range(w):
                if t < len(js):
                    rows[S].append(seqs[S][js[t]]); colmap[S][js[t]] = col + t
                else:
                    rows[S].append("-")
        col += w
    put_ins(-1)
    for i in range(n):
        for S in names:
            j = per[S][0][i]
            if j is None:
                rows[S].append("-")
            else:
                rows[S].append(seqs[S][j]); colmap[S][j] = col
        col += 1
        put_ins(i)
    rows = {S: "".join(r) for S, r in rows.items()}
    for S in names:
        if rows[S].replace("-", "") != seqs[S] or any(c is None for c in colmap[S]):
            die("%s 比对还原失败" % S)
        if any(b >= a for a, b in zip(colmap[S][1:], colmap[S][:-1])):
            die("%s 比对列不单调" % S)
    if len(set(len(r) for r in rows.values())) != 1:
        die("比对行长度不一致")
    return rows, colmap


def find_input(d, f):
    return f if os.path.isabs(f) else os.path.join(d, f)

def find_fasta(d, S, f):
    p = find_input(d, f)
    if os.path.isfile(p):
        return p
    norm = lambda x: x.replace("-", "_").upper()
    hits = []
    for pat in ("*", "*/*"):
        for q in glob.glob(os.path.join(d, pat)):
            b = os.path.basename(q)
            if (os.path.isfile(q) and norm(b).startswith(norm(S) + "_MITO")
                    and b.lower().endswith((".fa", ".fasta", ".fna"))):
                hits.append(q)
    if len(hits) == 1:
        return hits[0]
    if not hits:
        die("找不到样本 %s 的组装 fasta：%s 不存在，%s 中也没有 %s*Mito*.fa/.fasta/.fna\n"
            "请修改脚本开头配置中的 INPUT_DIR 或 SAMPLE_FASTA" % (S, p, d, S))
    die("样本 %s 找到多个候选 fasta：%s\n请在配置 SAMPLE_FASTA 中写明文件名" % (S, ", ".join(sorted(hits))))

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sample", action="append", help="样本名=fasta（不给则用配置 SAMPLE_FASTA）")
    ap.add_argument("--bed", action="append", help="注释 BED，可重复（不给则用配置 BED_FILES）")
    ap.add_argument("--outdir", default=OUTDIR)
    ap.add_argument("--input-dir", default=INPUT_DIR)
    ap.add_argument("--max-shift", type=int, default=MAX_SHIFT)
    ap.add_argument("--noncds-shift", choices=("upstream", "none"), default=NONCDS_SHIFT)
    a = ap.parse_args()
    if not a.sample:
        a.sample = ["%s=%s" % (S, find_fasta(a.input_dir, S, f)) for S, f in SAMPLE_FASTA]
    if not a.bed:
        a.bed = [find_input(a.input_dir, b) for b in BED_FILES]
    for b in a.bed:
        if not os.path.isfile(b): die("找不到注释 BED: %s（请修改配置 INPUT_DIR / BED_FILES）" % b)
    log_inputs = ["  BED: %s" % b for b in a.bed] + ["  " + x for x in a.sample]
    sys.stderr.write("输入文件:\n" + "\n".join(log_inputs) + "\n输出目录: %s\n" % a.outdir)
    os.makedirs(a.outdir, exist_ok=True)

    user = {}
    for b in a.bed:
        for r in read_bed(b):
            user.setdefault(r[0], []).append(r)

    names, seqs, seqids, finals, md5s = [], {}, {}, {}, {}
    qc, changes = [], []
    for item in a.sample:
        if "=" not in item:
            die("--sample 格式应为 样本名=fasta: %s" % item)
        S, path = item.split("=", 1)
        if S in seqs:
            die("样本 %s 重复" % S)
        seqid, seq = read_fa(path)
        if seqid in seqids.values():
            die("序列名 %s 在多个样本中重复" % seqid)
        names.append(S); seqs[S] = seq; seqids[S] = seqid
        md5s[S] = hashlib.md5(seq.encode()).hexdigest()
        L = len(seq)
        urows = sorted(user.get(seqid, []), key=lambda r: (r[1], r[2]))
        if not urows:
            die("注释中没有序列 %s（BED 第 1 列应与组装 fasta 的序列名一致）" % seqid)
        for r in urows:
            if not (0 <= r[1] < r[2] <= L) or r[5] not in "+-":
                die("%s %s 区间或链方向非法: %d-%d %s" % (S, r[3], r[1], r[2], r[5]))

        # CDS：读框检查，必要时整体平移
        shift = {}
        for k, (_, s, e, nm, ty, st) in enumerate(urows):
            if ty not in CDS_TYPES:
                continue
            ok, Lc, m3, sc, tail, ist = orf_check(seq, s, e, st)
            qc.append([S, "user", nm, s, e, st, Lc, m3, sc, tail, ist, "OK" if ok else "FAIL"])
            if ok:
                shift[k] = (0, "orf_ok")
                continue
            cands = [d for d in range(-a.max_shift, a.max_shift + 1) if d and orf_check(seq, s + d, e + d, st)[0]]
            cands.sort(key=lambda d: (abs(d), d))
            if not cands:
                die("%s %s 在 ±%d bp 内找不到合格读框，请检查注释" % (S, nm, a.max_shift))
            note = "orf_shift" + ("" if len(cands) == 1 or abs(cands[1]) > abs(cands[0]) else "_tie")
            shift[k] = (cands[0], note)
        cds_idx = sorted(shift)
        if not cds_idx:
            die("%s 注释中没有 CDS（第 5 列应为 CDS 或 protein_coding）" % S)

        feats = []
        for k, (_, s, e, nm, ty, st) in enumerate(urows):
            note = ""
            if k in shift:
                d, how = shift[k]
                ns, ne = s + d, e + d
            elif a.noncds_shift == "none":
                d, how, ns, ne = 0, "unchanged", s, e
            else:
                up = [shift[j][0] for j in cds_idx if j < k]
                dn = [shift[j][0] for j in cds_idx if j > k]
                d = up[-1] if up else 0
                how = "follow_upstream_cds"
                ns, ne = s + d, e + d
                if e == L:
                    ne = L                   # 伸到序列末端的特征（D-loop）终点不动
                if (up[-1] if up else 0) != (dn[0] if dn else d):
                    note = "boundary_uncertain"
            ns, ne = max(ns, 0), min(ne, L)
            if not ns < ne:
                die("%s %s 校正后区间非法" % (S, nm))
            feats.append((ns, ne, nm, ty, st))
            changes.append([S, nm, ty, st, s, e, ns, ne, ns - s, ne - e, how, note or "."])
            if ty in CDS_TYPES:
                ok, Lc, m3, sc, tail, ist = orf_check(seq, ns, ne, st)
                qc.append([S, "final", nm, ns, ne, st, Lc, m3, sc, tail, ist, "OK" if ok else "FAIL"])
                if not ok:
                    die("%s 校正后 %s 仍不合格" % (S, nm))
        finals[S] = feats
        nfix = sum(1 for k in shift if shift[k][0])
        sys.stderr.write("%s: %s %d bp，%d 个特征，CDS %d 个（平移 %d 个）\n"
                         % (S, seqid, L, len(feats), len(cds_idx), nfix))

    # 多序列比对
    sys.stderr.write("5 个样本两两比对（锚：%s）...\n" % names[0])
    rows, colmap = star_msa(names, seqs, os.path.join(a.outdir, ".ops_cache"))
    NC = len(rows[names[0]])
    sys.stderr.write("比对长度 %d 列\n" % NC)

    def feat_at(S, p0):
        hit = [f[2] for f in finals[S] if f[0] <= p0 < f[1]]
        return ",".join(hit) if hit else "intergenic"

    var_rows = []
    for c in range(NC):
        col = [rows[S][c] for S in names]
        if len(set(col)) == 1:
            continue
        var_rows.append([c + 1, "indel" if "-" in col else "snv"] + col)
    # 特征所在：用第一个在该列有碱基的样本的注释（逐列反查，先建 列→碱基 索引）
    inv = {S: {c: j for j, c in enumerate(colmap[S])} for S in names}
    for r in var_rows:
        c = r[0] - 1
        S0 = next(S for S in names if c in inv[S])
        r.append(feat_at(S0, inv[S0][c]))

    # 同名特征的比对列一致性
    fac, byname = [], {}
    for S in names:
        for ns, ne, nm, ty, st in finals[S]:
            byname.setdefault(nm, {})[S] = (colmap[S][ns] + 1, colmap[S][ne - 1] + 1)
    order = [f[2] for f in finals[names[0]]]
    for nm in order + sorted(set(byname) - set(order)):
        d = byname[nm]
        st_ = set(v[0] for v in d.values()); en_ = set(v[1] for v in d.values())
        r = [nm, len(d), "yes" if (len(d) == len(names) and len(st_) == 1 and len(en_) == 1) else "no"]
        for S in names:
            r += list(d.get(S, ("NA", "NA")))
        fac.append(r)
    n_incons = sum(1 for r in fac if r[2] == "no")

    # 写文件
    def write(name, cols, rws):
        with open(os.path.join(a.outdir, name), "w", encoding="utf-8", newline="\n") as fh:
            fh.write("\t".join(cols) + "\n")
            for r in rws:
                fh.write("\t".join(str(x) for x in r) + "\n")

    manifest, allbed = [], []
    for S in names:
        seq, seqid = seqs[S], seqids[S]
        fa = os.path.join(a.outdir, S + ".fa")
        with open(fa, "w", encoding="utf-8", newline="\n") as fh:
            fh.write(">%s\n" % seqid)
            for i in range(0, len(seq), 60):
                fh.write(seq[i:i + 60] + "\n")
        bed = os.path.join(a.outdir, S + "_features.bed")
        with open(bed, "w", encoding="utf-8", newline="\n") as fh:
            for ns, ne, nm, ty, st in finals[S]:
                line = "%s\t%d\t%d\t%s\t%s\t%s\n" % (seqid, ns, ne, nm, ty, st)
                fh.write(line); allbed.append(line)
        with open(os.path.join(a.outdir, S + "_features.gff3"), "w", encoding="utf-8", newline="\n") as fh:
            fh.write("##gff-version 3\n##sequence-region %s 1 %d\n" % (seqid, len(seq)))
            for ns, ne, nm, ty, st in finals[S]:
                gt = {"protein_coding": "CDS", "control_region": "D_loop", "D-loop": "D_loop",
                      "rep_origin": "origin_of_replication"}.get(ty, ty)
                fid = "%s_%s" % (seqid, nm.replace(" ", "_"))
                fh.write("%s\tstep3a\t%s\t%d\t%d\t.\t%s\t%s\tID=%s;Name=%s\n"
                         % (seqid, gt, ns + 1, ne, st, "0" if gt == "CDS" else ".", fid, nm))
        am = os.path.join(a.outdir, S + "_alnmap.tsv")
        with open(am, "w", encoding="utf-8", newline="\n") as fh:
            fh.write("pos1\tbase\taln_pos1\n")
            for j, b in enumerate(seq):
                fh.write("%d\t%s\t%d\n" % (j + 1, b, colmap[S][j] + 1))
        manifest.append([S, seqid, len(seq), md5s[S], os.path.abspath(fa), os.path.abspath(bed), os.path.abspath(am)])
    with open(os.path.join(a.outdir, "own_mito_msa.fa"), "w", encoding="utf-8", newline="\n") as fh:
        for S in names:
            fh.write(">%s %s\n" % (S, seqids[S]))
            for i in range(0, NC, 60):
                fh.write(rows[S][i:i + 60] + "\n")
    with open(os.path.join(a.outdir, "all_own_mito_features.bed"), "w", encoding="utf-8", newline="\n") as fh:
        fh.writelines(allbed)
    write("refs_manifest.tsv", ["sample", "seqid", "length", "md5", "fasta", "bed", "alnmap"], manifest)
    write("annotation_qc.tsv", ["sample", "annotation", "gene", "start0", "end", "strand", "length", "mod3",
                                "start_codon", "terminal", "internal_stops", "status"], qc)
    write("annotation_changes.tsv", ["sample", "name", "type", "strand", "user_start0", "user_end",
                                     "final_start0", "final_end", "d_start", "d_end", "method", "note"], changes)
    write("msa_variable_columns.tsv", ["aln_pos1", "type"] + names + ["feature"], var_rows)
    fcols = ["name", "n_samples", "consistent"]
    for S in names:
        fcols += [S + "_aln_start1", S + "_aln_end1"]
    write("feature_alignment_check.tsv", fcols, fac)
    nbad = sum(1 for r in qc if r[1] == "user" and r[-1] != "OK")
    sys.stderr.write("用户注释中不合格 CDS %d 个（已校正，见 annotation_changes.tsv）；样本间比对列不一致的特征 %d 个"
                     "（见 feature_alignment_check.tsv）；样本间差异列 %d 个\n" % (nbad, n_incons, len(var_rows)))
    sys.stderr.write("完成，输出在 %s\n" % os.path.abspath(a.outdir))


if __name__ == "__main__":
    main()
