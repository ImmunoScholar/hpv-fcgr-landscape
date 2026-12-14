#!/usr/bin/env python3
"""Stage 9 test: does the FCGR2B increase survive within marker-matched strata?
Per STAGE9_COMPOSITION_PREREG.md. Usage: python3 strata_test.py <strata.tsv>"""
import sys, os, csv, math, statistics
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paired_test import signrank_exact, dz, fp, min_detectable_dz
MIN_CELLS, MIN_STRAT, ALPHA, TRIVIAL, SUBST = 100, 30, 0.05, 0.5, 1.0

def main():
    b = {}
    for r in csv.DictReader(open(sys.argv[1], encoding="utf8"), delimiter="\t"):
        b.setdefault(r["patient"], {})[r["compartment"]] = r
    print("Stage 9: FCGR2B, tumour - blood, within marker strata\n")
    for st in ("mono_like", "mac_like"):
        P = [p for p, v in b.items() if {"BLOOD","TUMOUR"} <= set(v)
             and min(int(v[c]["n_myeloid"]) for c in ("BLOOD","TUMOUR")) >= MIN_CELLS
             and min(int(v[c]["n_"+st]) for c in ("BLOOD","TUMOUR")) >= MIN_STRAT
             and all(v[c]["log2cpm1_"+st] not in ("","NA") for c in ("BLOOD","TUMOUR"))]
        P.sort(key=lambda x: int(x.split("_")[1]))
        print("## %s stratum: %d patients clear >=%d cells both sides" % (st, len(P), MIN_STRAT))
        if len(P) < 6:
            print("   -> NOT EVALUABLE (prereg section 4): at n<=5 the smallest two-sided p is >0.05\n")
            continue
        d = [float(b[p]["TUMOUR"]["log2cpm1_"+st]) - float(b[p]["BLOOD"]["log2cpm1_"+st]) for p in P]
        _, pv, _, _ = signrank_exact(d)
        m, z = statistics.fmean(d), dz(d)
        v = ("TRIVIAL" if abs(m) < TRIVIAL else "small" if abs(m) < SUBST else "SUBSTANTIVE")
        print("   mean diff %+.3f log2 (%.2f-fold)  dz %+.3f  p=%s  up in %d/%d  -> %s"
              % (m, 2**abs(m), z, fp(pv), sum(1 for x in d if x > 0), len(d), v))
        print("   median cells: blood %d, tumour %d   R0.2 min detectable dz: %s\n"
              % (statistics.median([int(b[p]["BLOOD"]["n_"+st]) for p in P]),
                 statistics.median([int(b[p]["TUMOUR"]["n_"+st]) for p in P]),
                 min_detectable_dz(len(P))))
    un = [(p, int(v["BLOOD"]["n_unassigned"]), int(v["TUMOUR"]["n_unassigned"]))
          for p, v in b.items() if {"BLOOD","TUMOUR"} <= set(v)]
    print("## unassigned cells (scored zero on both sets), median blood %d / tumour %d"
          % (statistics.median([x[1] for x in un]), statistics.median([x[2] for x in un])))
    print("\nNo monocyte-vs-macrophage identity claim is made (prereg section 2, D-1).")

if __name__ == "__main__":
    main()
