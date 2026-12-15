# -*- coding: utf-8 -*-
"""Step 1. Analysis of step3c/3d/3e/3f/3w outputs (own-mitogenome design; no PQ740950.1).
Run via run_all.py, or standalone: python 01_analysis.py"""
import os, numpy as np, pandas as pd
from scipy.stats import betabinom, norm, t as tdist
from itertools import combinations
_REPO = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
_ROOT = os.environ.get("BUDO_ROOT") or _REPO
R = _ROOT
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import sample_ids as _sid; _sid.patch_pandas()   # tables on disk carry sequencing IDs, the code uses publication IDs
RES=os.path.join(R,"results")
OUT=os.path.join(RES,"tables"); os.makedirs(OUT, exist_ok=True)
def rd(p, **k): return pd.read_csv(os.path.join(R,p),sep="\t",**k)
S5=["GLN01","GLN02","GLN03","XZ01","XZ02"]; G=["GLN01","GLN02","GLN03"]; B=["XZ01","XZ02"]
st=rd("step3d/step3d_site_tests.tsv.gz"); ss=rd("step3d/step3d_sample_summary.tsv").set_index("sample")
wr=rd("step3c/window_retention_full.tsv")
ws=rd("step3d/step3d_window_summary.tsv"); mb=rd("step3d/step3d_mbias_long.tsv")
med=wr.groupby("sample").retained.median(); thr_rel=0.8*med
st["flags"]=st["flags"].fillna("")
fl=st["flags"].str.split(",")
st["edge"]=fl.apply(lambda f:"edge" in f); st["variant"]=fl.apply(lambda f:"variant" in f)
st["low_abs"]=fl.apply(lambda f:"low_retention" in f)
st["low_all5"]=fl.apply(lambda f:"low_retention_all5" in f)
st["low_rel"]=st.window_retention < st["sample"].map(thr_rel)
st["other_flag"]=st.edge|st.variant
st["low_main"]=st.low_rel|st.low_all5
RULES={"main":"low_main","relative_only":"low_rel","absolute_0.9":"low_abs","no_retention_flag":None}
def clean_mask(rule):
    c=~st.other_flag
    if RULES[rule]: c&=~st[RULES[rule]]
    return c
for r in RULES: st["clean_"+r]=clean_mask(r)
def region(f):
    if pd.isna(f): return "intergenic"
    f=str(f)
    if f=="D-loop": return "D-loop"
    if "rRNA" in f: return "rRNA"
    if f.startswith("trn"): return "tRNA"
    if f in("OL","intergenic"): return "intergenic"
    return "protein-coding"
st["region"]=st.feature.map(region)
tested=st[st.depth>=10].copy()
tested["call_bb"]=(tested.q_bb<0.05)&(tested.diff_pp>=1.0)
tested["call_binom"]=(tested.q_binom<0.05)&(tested.diff_pp>=1.0)
assert tested.call_bb.sum()==(st.call=="methylated").sum()

# ---------- Table 1: per-sample processing + levels ----------
c3=rd("step3c/step3c_summary.tsv").set_index("sample"); ds=rd("step3f/dedup_structure.tsv").set_index("sample")
wg=rd("step3w/wgs_mito_summary.tsv").set_index("sample"); ne=rd("step3e/step3e_nuclear_summary.tsv").set_index("sample")
cpgmed=tested[tested.context=="CG"].groupby("sample").depth.median()
t1=pd.DataFrame({"Subspecies":c3.subspecies,"Own mtDNA assembly (bp)":c3.ref_length,"Read pairs":c3.pairs_total,
 "Prefilter retained (%)":c3.prefiltered_pct,"Unique mtDNA pairs, mtDNA-only ref.":c3.A_unique,
 "Unique mtDNA pairs, combined ref.":c3.C_mito_pairs,"Retained in combined ref. (%)":c3.C_retained_pct,
 "Duplication (%)":ds.dup_pct_from_bams.round(1),"Pairs after deduplication":c3.C_dedup_pairs,
 "Median CpG depth (x)":cpgmed.round(0).astype(int),"Median 100-bp window retention":med.round(3),
 "mtDNA copy number (WGS)":wg.mtDNA_CN_est}).loc[S5]
t1.index.name="Sample"; t1.to_csv(f"{OUT}/T1_samples.tsv",sep="\t")

# ---------- Table 2: methylation levels by context, compartment ----------
def lvl(d): return 100*d.meth.sum()/d.depth.sum() if d.depth.sum()>0 else np.nan
rows=[]
for S in S5:
    d=st[st["sample"]==S]
    r=dict(Sample=S, Subspecies=ss.loc[S,"subspecies"])
    for ctx,lab in [("CG","CpG"),("CHG","CHG"),("CHH","CHH")]:
        r[f"mtDNA {lab} (%)"]=lvl(d[d.context==ctx])
    for ctx,lab in [("CG","CpG"),("CHH","CHH")]:
        r[f"mtDNA {lab}, clean (%)"]=lvl(d[(d.context==ctx)&d.clean_main])
    r["mtDNA-only ref. CpG (%)"]=c3.loc[S,"A_CpG"]
    r["Lambda CpG (%)"]=ss.loc[S,"lambda_CG"]; r["Lambda CHH (%)"]=ss.loc[S,"lambda_CHH"]
    r["Nuclear CpG (%)"]=ne.loc[S,"nuc_CpG_pct"]; r["Nuclear CHH (%)"]=ne.loc[S,"nuc_CHH_pct"]
    rows.append(r)
t2=pd.DataFrame(rows); t2.to_csv(f"{OUT}/T2_levels.tsv",sep="\t",index=False,float_format="%.4f")

# ---------- site calls ----------
calls=[]
for S in S5:
    for ctx in ["CG","CHG","CHH"]:
        d=tested[(tested["sample"]==S)&(tested.context==ctx)]
        r=dict(sample=S,context=ctx,sites_tested=len(d),bb_calls=int(d.call_bb.sum()),binom_calls=int(d.call_binom.sum()))
        for rule in RULES: r[f"bb_calls_clean_{rule}"]=int((d.call_bb&d["clean_"+rule]).sum())
        calls.append(r)
CA=pd.DataFrame(calls); CA.to_csv(f"{OUT}/site_calls_by_context.tsv",sep="\t",index=False)
MC=tested[tested.call_bb][["sample","context","pos","aln_pos1","strand","meth","depth","meth_pct","bg_pct","q_bb","feature","window_retention","flags","low_rel","clean_main"]]
MC.to_csv(f"{OUT}/methylated_calls_bb.tsv",sep="\t",index=False)

# ---------- subspecies comparison on shared CpGs ----------
cg=st[(st.context=="CG")&(st.cpg_in_all5.astype(str)=="yes")].copy()
cg["key"]=cg.cpg_aln_pos1.astype(int).astype(str)+cg.strand
chh_bg={rule:{S:lvl(st[(st["sample"]==S)&(st.context=="CHH")&st["clean_"+rule]]) for S in S5} for rule in RULES}
perms=[c for c in combinations(S5,3)]
rng=np.random.default_rng(11)
def compare(rule, regname):
    c=cg if regname=="all" else cg[cg.region==regname]
    ok=c.groupby("key")["clean_"+rule].all() & (c.groupby("key").depth.min()>0)
    keys=ok[ok].index
    if len(keys)==0: return None
    M=c[c.key.isin(keys)].pivot_table(index="key",columns="sample",values="meth",aggfunc="sum")[S5].values
    D=c[c.key.isin(keys)].pivot_table(index="key",columns="sample",values="depth",aggfunc="sum")[S5].values
    bg=np.array([chh_bg[rule][S] for S in S5])
    def metric(M,D): return 100*M.sum(0)/D.sum(0)-bg
    x=metric(M,D); g=x[:3]; b=x[3:]
    diff=g.mean()-b.mean()
    bs=[]
    for _ in range(4000):
        i=rng.integers(0,len(keys),len(keys)); y=metric(M[i],D[i]); bs.append(y[:3].mean()-y[3:].mean())
    lo,hi=np.quantile(bs,[0.025,0.975])
    v1,v2=g.var(ddof=1)/3,b.var(ddof=1)/2; se=np.sqrt(v1+v2); df=se**4/(v1**2/2+v2**2/1)
    tq=tdist.ppf(0.975,df)
    pd_=[]
    for c3_ in perms:
        gi=[S5.index(s) for s in c3_]; bi=[i for i in range(5) if i not in gi]; pd_.append(x[gi].mean()-x[bi].mean())
    pperm=np.mean(np.abs(pd_)>=abs(diff)-1e-12)
    mde=(tq+tdist.ppf(0.8,df))*se
    out=dict(rule=rule,region=regname,n_strand_sites=len(keys),diff_G_minus_B=diff,site_boot_lo95=lo,site_boot_hi95=hi,
             welch_lo95=diff-tq*se,welch_hi95=diff+tq*se,welch_df=df,SE_between=se,MDE80_pp=mde,p_perm=pperm)
    for S,v in zip(S5,x): out["excess_"+S]=v
    return out
cmp=[compare(r,reg) for r in RULES for reg in ["all","D-loop","protein-coding","rRNA","tRNA"]]
CMP=pd.DataFrame([c for c in cmp if c]); CMP.to_csv(f"{OUT}/T3_subspecies_comparison.tsv",sep="\t",index=False,float_format="%.4f")

# ---------- detection limits ----------
samp=[]
for S in S5:
    a=st[(st["sample"]==S)&(st.context=="CG")&st.clean_main&(st.depth>0)]
    h=st[(st["sample"]==S)&(st.context=="CHH")&st.clean_main&(st.depth>0)]
    est=100*(a.meth.sum()/a.depth.sum()-h.meth.sum()/h.depth.sum())
    cm,cd,hm,hd=a.meth.values,a.depth.values,h.meth.values,h.depth.values
    bs=[]
    for _ in range(4000):
        i=rng.integers(0,len(cm),len(cm)); j=rng.integers(0,len(hm),len(hm))
        bs.append(100*(cm[i].sum()/cd[i].sum()-hm[j].sum()/hd[j].sum()))
    bs=np.array(bs)
    samp.append(dict(sample=S,n_CpG_sites=len(cm),CpG_calls=int(cd.sum()),n_CHH_sites=len(hm),excess_pp=est,
                     upper95_one_sided=np.quantile(bs,0.95),SE=bs.std(),MDE80_pp=(norm.ppf(0.95)+norm.ppf(0.8))*bs.std()))
SL=pd.DataFrame(samp)
xm=SL.excess_pp.values; pooled=dict(mean=xm.mean(),sd=xm.std(ddof=1),upper95=xm.mean()+tdist.ppf(0.95,4)*xm.std(ddof=1)/np.sqrt(5))
def site_mde(d,bg,r,alpha,power=0.8):
    a0=bg*(1-r)/r; b0=(1-bg)*(1-r)/r
    k=int(betabinom.isf(alpha,d,a0,b0))+1
    while betabinom.sf(k-1,d,a0,b0)>alpha: k+=1
    while k>0 and betabinom.sf(k-2,d,a0,b0)<=alpha: k-=1
    lo,hi=bg,1.0
    for _ in range(40):
        p=(lo+hi)/2; a=p*(1-r)/r; b=(1-p)*(1-r)/r
        if betabinom.sf(k-1,d,a,b)>=power: hi=p
        else: lo=p
    return 100*hi
SDr=[]
for S in S5:
    a=tested[(tested["sample"]==S)&(tested.context=="CG")&tested.clean_main]
    mtest=(tested[(tested["sample"]==S)&(tested.context=="CG")]).shape[0]
    q=a.depth.quantile([0.1,0.5,0.9]).astype(int)
    for lab,d in zip(["P10","median","P90"],q):
        SDr.append(dict(sample=S,depth_quantile=lab,depth=int(d),MDL_nominal_pct=site_mde(d,ss.loc[S,"lambda_CG"]/100,ss.loc[S,"rho_CHH"],0.05),
                        MDL_BH_pct=site_mde(d,ss.loc[S,"lambda_CG"]/100,ss.loc[S,"rho_CHH"],0.05/mtest),n_tests=mtest))
SD=pd.DataFrame(SDr)
# clean CpG with point estimate above sample MDL?
with open(f"{OUT}/T4_detection_limits.tsv","w",encoding="utf-8") as f:
    f.write("# A. Sample level: clean CpG minus clean CHH (percentage points), site bootstrap 4000, relative low-retention rule\n"); SL.to_csv(f,sep="\t",index=False,float_format="%.4f")
    f.write("# pooled five samples: mean %.4f sd %.4f one-sided 95%% upper %.4f\n"%(pooled["mean"],pooled["sd"],pooled["upper95"]))
    f.write("\n# B. Site level: beta-binomial 80%-power detectable CpG methylation (%), background lambda CpG, overdispersion rho_CHH\n"); SD.to_csv(f,sep="\t",index=False,float_format="%.3f")
SL.to_csv(f"{OUT}/DL_sample.tsv",sep="\t",index=False); SD.to_csv(f"{OUT}/DL_site.tsv",sep="\t",index=False)
st.to_pickle(f"{OUT}/st.pkl")
