#!/usr/bin/env python3
"""Stage 6: N-glycan processing, frozen test. See STAGE6_GLYCO_PREREG.md.

EXPLORATORY and NON-BLIND (prereg section 0): directions were visible before testing,
so no direction here counts as a successful prediction. This measures myeloid N-glycan
processing capacity, NOT IgG Fc glycosylation (prereg section 1).

Usage: python3 glyco_test.py <paired_pseudobulk.tsv>
"""
import sys, os, csv, math, statistics
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from paired_test import signrank_exact, dz, bh, fp, min_detectable_dz

GENES = ("MGAT1", "B4GALT1", "MAN2A1")        # prereg section 3, det >= 0.10 both sides
EXCLUDED = ("MGAT2", "ST6GAL1", "MAN2A2", "FUT8", "MGAT3")
MIN_CELLS, ALPHA = 100, 0.05
SUBSTANTIVE, TRIVIAL = 1.0, 0.5               # D-14 floors, unchanged
SPECIFIED = {"MGAT1": +1, "B4GALT1": -1, "MAN2A1": -1}


def main():
    rows = [r for r in csv.DictReader(open(sys.argv[1], encoding="utf8"), delimiter="\t")
            if r["cell_type"] == "MONO_MAC"]
    b = {}
    for r in rows:
        b.setdefault((r["gene"], r["patient"]), {})[r["compartment"]] = r
    P = sorted({p for (g, p), v in b.items()
                if "BLOOD" in v and "TUMOUR" in v
                and int(v["BLOOD"]["n_cells"]) >= MIN_CELLS
                and int(v["TUMOUR"]["n_cells"]) >= MIN_CELLS},
               key=lambda x: int(x.split("_")[1]))
    print("=" * 74)
    print("Stage 6 -- N-glycan processing. EXPLORATORY, NON-BLIND (prereg section 0).")
    print("This is NOT IgG Fc glycosylation (prereg section 1).")
    print("=" * 74)
    print("\n## %d pairs; diff = TUMOUR - BLOOD" % len(P))
    res = []
    for g in GENES:
        d = [float(b[(g, p)]["TUMOUR"]["log2cpm1"]) - float(b[(g, p)]["BLOOD"]["log2cpm1"])
             for p in P]
        _, p, _, _ = signrank_exact(d)
        res.append((g, statistics.fmean(d), dz(d), p,
                    statistics.fmean([float(b[(g, q)]["BLOOD"]["frac_detected"]) for q in P]),
                    statistics.fmean([float(b[(g, q)]["TUMOUR"]["frac_detected"]) for q in P]),
                    sum(1 for x in d if x > 0)))
    adj = bh([r[3] for r in res])
    print("\n   %-9s %10s %8s %9s %9s %8s %8s %6s"
          % ("gene", "mean diff", "dz", "p", "p_BH", "det_bld", "det_tum", "up"))
    for (g, m, z, p, db, dt, up), pa in zip(res, adj):
        print("   %-9s %+10.3f %+8.3f %9s %9s %8.3f %8.3f %4d/%d%s"
              % (g, m, z, fp(p), fp(pa), db, dt, up, len(P), "  *" if pa < ALPHA else ""))
    print("\n   magnitude verdicts (prereg section 5):")
    coherent = True
    for (g, m, z, p, db, dt, up), pa in zip(res, adj):
        a = abs(m)
        v = ("TRIVIAL (<%.1f, likely technical)" % TRIVIAL if a < TRIVIAL
             else "consistent but SMALL" if a < SUBSTANTIVE
             else "SUBSTANTIVE" if pa < ALPHA else "not significant")
        agree = (m > 0) == (SPECIFIED[g] > 0)
        coherent &= agree and pa < ALPHA
        print("     %-9s %+.3f log2 (%.2f-fold)  %-34s  direction as specified: %s"
              % (g, m, 2 ** a, v, "yes" if agree else "NO"))
    print("\n   R0.2: minimum detectable dz at 0.80 power, n=%d: %s"
          % (len(P), min_detectable_dz(len(P))))
    print("\n## NOT EVALUABLE (detection < 0.10 one or both sides) -- NEVER reported as null:")
    print("   %s" % ", ".join(EXCLUDED))
    print("   FUT8 matters most for IgG effector function and is among these. Say so.")
    print("\n## CONCLUSION (prereg section 6)")
    print("   coherent three-gene shift in the specified directions: %s" % ("YES" if coherent else "NO"))
    if not coherent:
        print("   -> no coherent pattern. Report per gene; interpret nothing further.")
    print("   No HPV comparison was computed (prereg section 7).")
    print("=" * 74)


if __name__ == "__main__":
    main()
