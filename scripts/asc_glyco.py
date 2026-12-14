#!/usr/bin/env python3
"""Stage 7: glycosylation machinery in sorted B-cell populations. DESCRIPTIVE ONLY.

Per STAGE7_ASC_PREREG.md section 0: 4 sites per cell state means the smallest attainable
two-sided p is 0.125, so NO TEST IS RUN and no p-value is computed. This script reports
per-sample counts, CPM and log2(CPM+1), with every individual value shown.

Ensembl IDs were resolved from the Ensembl REST API on 2026-12-14, not from memory.

Usage: python3 asc_glyco.py <dir_of_counts_files> <out_tsv>
"""
import sys, os, gzip, glob, csv, math

GLYCO = {"FUT8":"ENSG00000033170","B4GALT1":"ENSG00000086062","B4GALT2":"ENSG00000117411",
         "ST6GAL1":"ENSG00000073849","MGAT1":"ENSG00000131446","MGAT2":"ENSG00000168282",
         "MGAT3":"ENSG00000128268","MGAT4A":"ENSG00000071073","MGAT5":"ENSG00000152127",
         "MAN2A1":"ENSG00000112893","MAN2A2":"ENSG00000196547",
         "SLC35A2":"ENSG00000102100","SLC35C1":"ENSG00000181830"}
REG   = {"IKZF1":"ENSG00000185811","RUNX1":"ENSG00000159216","RUNX3":"ENSG00000020633"}
IDENT = {"PRDM1":"ENSG00000057657","XBP1":"ENSG00000100219",
         "MZB1":"ENSG00000170476","SDC1":"ENSG00000115884"}
PANEL = {**GLYCO, **REG, **IDENT}
IDENT_MIN_CPM = 100.0      # section 2 expectation 2: ASC must clear this on identity controls
FUT8_MIN_COUNT = 100       # section 2 expectation 3


def read_counts(path):
    """featureCounts output: comment line, header, then Geneid..length, counts in col 7."""
    v = {}
    with gzip.open(path, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("#") or line.startswith("Geneid"):
                continue
            p = line.rstrip("\n").split("\t")
            if len(p) >= 7 and p[0].startswith("ENSG"):
                v[p[0].split(".")[0]] = int(p[6])
    if not v:
        sys.exit("FAIL: no ENSG rows parsed from %s" % path)
    return v


def label(fn):
    """GSM accession from the filename; the state/site map is applied by the caller."""
    return os.path.basename(fn).split("_")[0]


# sample annotation, read from the GEO records on 2026-12-14
ANN = {
 "GSM4497813":("activated","Influenza PBMC"), "GSM4497814":("ASC","Influenza PBMC"),
 "GSM4497815":("GC","LN2"),  "GSM4497816":("activated","LN2"), "GSM4497817":("ASC","LN2"),
 "GSM4497818":("GC","TIL2"), "GSM4497819":("activated","TIL2"),"GSM4497820":("ASC","TIL2"),
 "GSM4497821":("GC","TIL1"), "GSM4497822":("activated","TIL1"),"GSM4497823":("ASC","TIL1"),
 "GSM4497824":("GC","LN1"),  "GSM4497825":("activated","LN1"), "GSM4497826":("ASC","LN1"),
 "GSM4497827":("naive","LN1"),
}


def main():
    d, out = sys.argv[1], sys.argv[2]
    files = sorted(glob.glob(os.path.join(d, "*counts.txt.gz")))
    if not files:
        sys.exit("FAIL: no *counts.txt.gz in %s" % d)
    print("== %d count files" % len(files))
    rows, lib = [], {}
    for f in files:
        gsm = label(f)
        if gsm not in ANN:
            sys.exit("FAIL: %s is not in the sample annotation. Refusing to guess." % gsm)
        v = read_counts(f)
        tot = sum(v.values())
        lib[gsm] = tot
        state, site = ANN[gsm]
        for sym, ens in PANEL.items():
            c = v.get(ens)
            if c is None:
                sys.exit("FAIL: %s (%s) absent from %s" % (sym, ens, gsm))
            cpm = c / tot * 1e6
            rows.append(dict(gsm=gsm, state=state, site=site, gene=sym, ensembl=ens,
                             counts=c, cpm=round(cpm, 3),
                             log2cpm1=round(math.log2(cpm + 1), 4), libsize=tot,
                             panel=("glyco" if sym in GLYCO else
                                    "regulator" if sym in REG else "identity")))
        print("   %-11s %-9s %-15s library %12s" % (gsm, state, site, format(tot, ",")))

    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    with open(out, "w", encoding="utf8", newline="") as o:
        w = csv.DictWriter(o, fieldnames=list(rows[0]), delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    print("\n== wrote %s : %d rows" % (out, len(rows)))

    g = {}
    for r in rows:
        g[(r["gene"], r["state"])] = r

    print("\n## CHECK (prereg section 2, expectation 2): ASC identity controls")
    ok = True
    for sym in IDENT:
        vals = [(r["site"], r["cpm"]) for r in rows if r["gene"] == sym and r["state"] == "ASC"]
        bad = [s for s, c in vals if c < IDENT_MIN_CPM]
        ok &= not bad
        print("   %-7s ASC CPM: %s%s" % (sym, ", ".join("%s=%.0f" % v for v in vals),
                                         "   *** BELOW %.0f: %s ***" % (IDENT_MIN_CPM, bad) if bad else ""))
    print("   -> sort verified: %s" % ("YES" if ok else "NO -- report as UNVERIFIED and interpret nothing else"))

    print("\n## CHECK (expectation 3): FUT8 and ST6GAL1 measurable in every ASC")
    for sym in ("FUT8", "ST6GAL1"):
        vals = [(r["site"], r["counts"]) for r in rows if r["gene"] == sym and r["state"] == "ASC"]
        bad = [s for s, c in vals if c < FUT8_MIN_COUNT]
        print("   %-8s counts: %s%s" % (sym, ", ".join("%s=%d" % v for v in vals),
                                        "   *** BELOW %d: %s ***" % (FUT8_MIN_COUNT, bad) if bad else "   OK"))
    print("   (Stage 6 scRNA-seq detection: FUT8 0.028, ST6GAL1 0.053 -- both not evaluable there.)")

    print("\n## glycosylation machinery, median CPM by state (ALL values are in the TSV)")
    import statistics
    states = ["ASC", "GC", "activated"]
    print("   %-9s %s" % ("gene", " ".join("%12s" % s for s in states)))
    for sym in GLYCO:
        line = []
        for s in states:
            v = [r["cpm"] for r in rows if r["gene"] == sym and r["state"] == s]
            line.append("%12.1f" % statistics.median(v) if v else "%12s" % "-")
        print("   %-9s %s" % (sym, " ".join(line)))

    print("\n== NO TEST WAS RUN and no p-value was computed (prereg section 0).")
    print("== 4 sites per state; smallest attainable two-sided p would be 0.125.")
    print("== Enzyme transcript is NOT glycan (prereg section 3).")


if __name__ == "__main__":
    main()
