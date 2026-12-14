#!/usr/bin/env python3
"""Stage 8: cross-dataset check of the WNT3-B4GALT1 link in GSE270270 B cells.

PRE-SPECIFIED BEFORE RUNNING (no value had been computed when this was written):
  H1  WNT3 and B4GALT1 correlate positively across the 12 B-cell samples.
  H2  Control: B4GALT1 vs ST6GAL1 (both established IgG glycan enzymes) correlate.
  H3  Control: WNT3 vs MZB1 (unrelated) does not.
A positive H1 with a null H3 is the only pattern supporting a specific WNT3-B4GALT1 link.

WHAT THIS CANNOT DO: the IgG galactosylation measurements are NOT in GEO. This tests the
transcript-transcript arm only. The transcript-glycan arm needs the paper's supplement
(PMID 42667654) and is not addressed here.

n = 12. Spearman p by permutation (20,000). Treat as exploratory.

Usage: python3 wnt3_validation.py <dir> <out_tsv>
"""
import sys, os, gzip, glob, csv, math, random, statistics

IDS = {"WNT3":"ENSG00000108379","B4GALT1":"ENSG00000086062","ST6GAL1":"ENSG00000073849",
       "FUT8":"ENSG00000033170","MGAT1":"ENSG00000131446","MZB1":"ENSG00000170476"}

def rank(v):
    s=sorted(range(len(v)),key=lambda i:v[i]); r=[0.0]*len(v); i=0
    while i<len(v):
        j=i
        while j+1<len(v) and v[s[j+1]]==v[s[i]]: j+=1
        for k in range(i,j+1): r[s[k]]=(i+j)/2+1
        i=j+1
    return r

def spearman(a,b):
    ra,rb=rank(a),rank(b); n=len(a)
    ma,mb=statistics.fmean(ra),statistics.fmean(rb)
    num=sum((x-ma)*(y-mb) for x,y in zip(ra,rb))
    den=math.sqrt(sum((x-ma)**2 for x in ra)*sum((y-mb)**2 for y in rb))
    return num/den if den else float("nan")

def perm_p(a,b,n=20000,seed=7):
    o=abs(spearman(a,b)); rng=random.Random(seed); c=0; bb=list(b)
    for _ in range(n):
        rng.shuffle(bb)
        if abs(spearman(a,bb))>=o-1e-12: c+=1
    return (c+1)/(n+1)

def main():
    d,out=sys.argv[1],sys.argv[2]
    files=sorted(glob.glob(os.path.join(d,"*.txt.gz")))
    if len(files)!=12: sys.exit("FAIL: expected 12 files, found %d"%len(files))
    E={k:[] for k in IDS}; names=[]
    for f in files:
        v={}
        for line in gzip.open(f,"rt",errors="replace"):
            p=line.rstrip("\n").split("\t")
            # GSE270270 is keyed by SYMBOL (unlike GSE149327, which uses ENSG)
            if len(p)>=2 and p[0] and p[0]!="Geneid":
                try: v[p[0]]=int(float(p[-1]))
                except ValueError: pass
        if not v: sys.exit("FAIL: no gene rows in %s"%f)
        tot=sum(v.values())
        grp=("Lean" if "Lean" in f else "Obese_T2D" if "T2D" in f else "Obese")
        names.append((os.path.basename(f).split("_")[0],grp))
        for s in IDS:
            if s not in v: sys.exit("FAIL: %s absent from %s"%(s,f))
            E[s].append(v[s]/tot*1e6)
    print("== 12 B-cell samples: %s"%dict((g,sum(1 for _,x in names if x==g)) for _,g in names))
    print("\n   %-9s %10s %10s %10s"%("gene","median CPM","min","max"))
    for s in IDS: print("   %-9s %10.2f %10.2f %10.2f"%(s,statistics.median(E[s]),min(E[s]),max(E[s])))
    print("\n## correlations across the 12 samples (Spearman, permutation p)")
    tests=[("H1","WNT3","B4GALT1"),("H2 control","B4GALT1","ST6GAL1"),
           ("H3 control","WNT3","MZB1"),("extra","WNT3","FUT8"),("extra","WNT3","MGAT1")]
    rows=[]
    for lab,x,y in tests:
        r=spearman(E[x],E[y]); p=perm_p(E[x],E[y])
        rows.append(dict(test=lab,gene_x=x,gene_y=y,rho=round(r,3),p=round(p,4)))
        print("   %-11s %-9s vs %-9s rho=%+.3f  p=%.4f%s"%(lab,x,y,r,p,"  *" if p<0.05 else ""))
    with open(out,"w",encoding="utf8",newline="") as o:
        w=csv.DictWriter(o,fieldnames=list(rows[0]),delimiter="\t"); w.writeheader(); w.writerows(rows)
    print("\n== wrote %s"%out)
    print("== The IgG galactosylation arm is NOT tested: those values are not in GEO.")
    print("== n=12, exploratory. WNT3 is a single-study lead (GLYCAN_EVIDENCE_MATRIX.md 2.1).")

if __name__=="__main__": main()
