#!/usr/bin/env python3
"""Stage 4, per-cell FCGR3A follow-up: the frozen test.

Applies STAGE4_PERCELL_PREREG.md sections 4-7 to the output of percell_fcgr3a.R.

THIS ANALYSIS IS EXPLORATORY. Section 0 of that document: the hypothesis was generated
by the Stage 3 data, and no independent dataset can test it (GSE182227 and GSE226620 have
no blood). Nothing here may be reported as confirmatory and no successful prediction may
be claimed. What it CAN do is falsify the subset mechanism. This script therefore prints
"consistent with" / "REJECTED" / "indeterminate", never "confirmed".

Every threshold is hard-coded FROM the pre-registration. They are not parameters.

Usage:
  python -I percell_test.py <percell.tsv>
"""
import sys, csv, math, statistics, collections

# ---- frozen from STAGE4_PERCELL_PREREG.md ---------------------------------
MIN_CELLS       = 100     # Stage 3 rule, carried forward
MIN_EXPRESSORS  = 30      # section 3, the new rule
ALPHA           = 0.05

GINI_TRIVIAL     = 0.02   # section 5
GINI_SUBSTANTIVE = 0.05
S3_TRIVIAL       = 0.10
S3_SUBSTANTIVE   = 0.25
DZ_UNRELIABLE    = 10.0

S2_SUBSET_MAX    = 0.5    # section 4: min|D_trim| <= 0.5*|D_full| supports the subset
S2_BROAD_MIN     = 0.8    # min|D_trim| >= 0.8*|D_full| rejects it
# Trim fractions scanned, prereg section 4 as amended (CHANGELOG D-17). A single f=0.10
# could only detect a subset of at most 10% of expressors, which biased S2 toward
# rejecting the subset mechanism. The 0.5/0.8 bounds above are UNCHANGED from the frozen
# version; only the trim range moved.
TRIM_F = (0.05, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60)

NONCLASSICAL = ("MS4A7", "CDKN1C", "LST1", "TCF7L2")
CLASSICAL    = ("FCN1", "S100A8", "S100A9")
S3_MARKERS   = NONCLASSICAL + CLASSICAL


# ---- exact Wilcoxon signed-rank (same implementation as Stage 3) ----------
def signrank_exact(diffs):
    nz = [d for d in diffs if d != 0.0]
    n_zero = len(diffs) - len(nz)
    n = len(nz)
    if n == 0:
        return 0.0, 1.0, 0, n_zero
    order = sorted(range(n), key=lambda i: abs(nz[i]))
    ranks = [0.0] * n
    i = 0
    while i < n:
        j = i
        while j + 1 < n and abs(nz[order[j + 1]]) == abs(nz[order[i]]):
            j += 1
        r = (i + j) / 2.0 + 1.0
        for k in range(i, j + 1):
            ranks[order[k]] = r
        i = j + 1
    W = sum(ranks[i] for i in range(n) if nz[i] > 0)
    if n > 22:
        mu = n * (n + 1) / 4.0
        sd = math.sqrt(n * (n + 1) * (2 * n + 1) / 24.0)
        return W, 2 * (1 - statistics.NormalDist().cdf(abs((W - mu) / sd))), n, n_zero
    cnt = collections.Counter()
    for mask in range(1 << n):
        s = 0.0
        for i in range(n):
            if mask >> i & 1:
                s += ranks[i]
        cnt[round(s, 4)] += 1
    tot = sum(cnt.values())
    mu = sum(ranks) / 2.0
    obs = abs(W - mu)
    return W, min(1.0, sum(v for w, v in cnt.items()
                           if abs(w - mu) >= obs - 1e-9) / tot), n, n_zero


def dz(diffs):
    if len(diffs) < 2:
        return float("nan")
    sd = statistics.stdev(diffs)
    return float("nan") if sd == 0 else statistics.fmean(diffs) / sd


def min_detectable_dz(n, target=0.80, alpha=0.05, nsim=6000, seed=23):
    import random
    if n < 2:
        return None
    if n <= 22:
        cnt = collections.Counter()
        for mask in range(1 << n):
            cnt[sum(i + 1 for i in range(n) if mask >> i & 1)] += 1
        tot = sum(cnt.values())
        cum, lo = 0, None
        for w in sorted(cnt):
            cum += cnt[w]
            if 2 * cum / tot <= alpha:
                lo = w
            else:
                break
        if lo is None:
            return None
        hi = n * (n + 1) // 2 - lo
    else:
        mu = n * (n + 1) / 4.0
        sd = math.sqrt(n * (n + 1) * (2 * n + 1) / 24.0)
        lo, hi = mu - 1.959964 * sd, mu + 1.959964 * sd
    rng = random.Random(seed)
    d = 0.0
    while d < 3.0:
        d += 0.05
        hits = 0
        for _ in range(nsim):
            s = [rng.gauss(d, 1) for _ in range(n)]
            rk = sorted(range(n), key=lambda i: abs(s[i]))
            w = sum(k + 1 for k, i in enumerate(rk) if s[i] > 0)
            if w <= lo or w >= hi:
                hits += 1
        if hits / nsim >= target:
            return round(d, 2)
    return None


def bh(pvals):
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    adj, prev = [0.0] * m, 1.0
    for rank, i in enumerate(reversed(order), start=1):
        prev = min(prev, pvals[i] * m / (m - rank + 1))
        adj[i] = min(1.0, prev)
    return adj


def fp(v):
    return ("%.2e" % v) if v < 1e-4 else ("%.4f" % v)


def verdict(mag, trivial, substantive, d, p_adj):
    notes = []
    if not math.isnan(d) and abs(d) > DZ_UNRELIABLE:
        notes.append("dz UNRELIABLE (degenerate variance)")
    a = abs(mag)
    if a < trivial:
        notes.append("TRIVIAL (<%.2f)" % trivial)
    elif a < substantive:
        notes.append("small (%.2f-%.2f)" % (trivial, substantive))
    elif p_adj < ALPHA:
        notes.append("SUBSTANTIVE")
    return "; ".join(notes) or "not significant"


def main():
    rows = list(csv.DictReader(open(sys.argv[1], encoding="utf8"), delimiter="\t"))
    byp = {}
    for r in rows:
        byp.setdefault(r["patient"], {})[r["compartment"]] = r

    def num(r, k):
        v = r.get(k, "")
        return float("nan") if v in ("", "NA", None) else float(v)

    included, excluded = [], []
    for p in sorted(byp, key=lambda x: int(x.split("_")[1])):
        d = byp[p]
        if "BLOOD" not in d or "TUMOUR" not in d:
            excluded.append((p, "missing a compartment")); continue
        nm = [int(d[c]["n_myeloid"]) for c in ("BLOOD", "TUMOUR")]
        ne = [int(d[c]["n_expressors"]) for c in ("BLOOD", "TUMOUR")]
        if min(nm) < MIN_CELLS:
            excluded.append((p, "myeloid %d/%d" % tuple(nm))); continue
        if min(ne) < MIN_EXPRESSORS:
            excluded.append((p, "expressors %d/%d" % tuple(ne))); continue
        included.append(p)

    print("=" * 78)
    print("Stage 4 per-cell FCGR3A follow-up -- EXPLORATORY (prereg section 0)")
    print("The hypothesis came from the Stage 3 data and no independent data can test it.")
    print("No result below may be reported as confirmatory. The mechanism can be REJECTED.")
    print("=" * 78)

    n = len(included)
    print("\n## inclusion: >=%d myeloid AND >=%d FCGR3A expressors in BOTH compartments"
          % (MIN_CELLS, MIN_EXPRESSORS))
    print("   included: %d of %d patients" % (n, len(byp)))
    if excluded:
        print("   excluded: " + ", ".join("%s (%s)" % e for e in excluded))
    print("   Stage 3 used 21 pairs under a DIFFERENT rule. A different count here is")
    print("   expected and is not a discrepancy (prereg section 3).")
    if n < 5:
        sys.exit("\nSTOP: %d patients is too few for any paired test. Not proceeding." % n)

    mdz = min_detectable_dz(n)
    print("   minimum detectable dz at 0.80 power, n=%d: dz = %s" % (n, mdz))

    # ---- S1: Gini among expressors -----------------------------------------
    print("\n## S1 (primary): Gini of FCGR3A counts AMONG EXPRESSING myeloid cells")
    print("   Conditioning on expressors removes the detection-rate confound of prereg")
    print("   section 2 (blood detects FCGR3A in fewer cells, which would concentrate")
    print("   counts by arithmetic alone).")
    gb = [num(byp[p]["BLOOD"], "gini_expressors") for p in included]
    gt = [num(byp[p]["TUMOUR"], "gini_expressors") for p in included]
    pairsg = [(b, t) for b, t in zip(gb, gt) if not (math.isnan(b) or math.isnan(t))]
    diffs1 = [b - t for b, t in pairsg]          # BLOOD - TUMOUR
    W, p1, nu, nz = signrank_exact(diffs1)
    d1, m1 = dz(diffs1), statistics.fmean(diffs1)
    print("\n   n=%d  mean Gini blood %.3f, tumour %.3f  ->  blood-tumour %+.3f"
          % (len(diffs1), statistics.fmean([b for b, _ in pairsg]),
             statistics.fmean([t for _, t in pairsg]), m1))
    print("   dz %+.3f   p=%s   blood higher in %d/%d patients"
          % (d1, fp(p1), sum(1 for x in diffs1 if x > 0), len(diffs1)))
    print("   magnitude: %s" % verdict(m1, GINI_TRIVIAL, GINI_SUBSTANTIVE, d1, p1))
    # The subset mechanism predicts blood MORE concentrated than tumour. A difference that
    # is near zero OR NEGATIVE (tumour equally or more concentrated) therefore fails to
    # support it and counts against it -- it is not "equivocal". Only a difference in the
    # predicted direction but below the substantive floor is equivocal.
    s1_subset = (p1 < ALPHA and m1 >= GINI_SUBSTANTIVE)
    s1_null = (p1 >= ALPHA or m1 < GINI_TRIVIAL)
    print("   -> S1 %s" % ("favours the SUBSET mechanism (blood more concentrated)"
                           if s1_subset else
                           ("shows NO concentration difference in the predicted direction"
                            + (" (tumour is in fact slightly more concentrated)"
                               if m1 < 0 else "")) if s1_null else
                           "is equivocal (right direction, below the %.2f floor)"
                           % GINI_SUBSTANTIVE))

    # ---- S2: the leave-out test --------------------------------------------
    print("\n## S2 (primary): leave-out test -- drop the top f of each patient's")
    print("   FCGR3A-expressing cells per compartment, for a RANGE of f, then recompute.")
    df = [num(byp[p]["TUMOUR"], "log2cpm1_full") - num(byp[p]["BLOOD"], "log2cpm1_full")
          for p in included]
    usable = [p for p, a in zip(included, df) if not math.isnan(a)]
    D_full = statistics.fmean([a for a in df if not math.isnan(a)])
    print("\n   D_full  (all myeloid cells)      = %+.3f log2   over %d patients"
          % (D_full, len(usable)))
    print("   NOTE: Stage 3's -0.715 was measured on its own 21 pairs and is NOT D_full")
    print("         unless the included set happens to be identical.")
    print("\n   trim curve -- the SHAPE is the evidence, not any single point:")
    print("   %6s %12s %10s %14s" % ("f", "D_trim", "ratio", "cells dropped"))
    curve = []
    for f in TRIM_F:
        col = "log2cpm1_trim%02d" % round(f * 100)
        vals = [num(byp[p]["TUMOUR"], col) - num(byp[p]["BLOOD"], col) for p in usable]
        vals = [v for v in vals if not math.isnan(v)]
        if not vals:
            continue
        Dt = statistics.fmean(vals)
        r = abs(Dt) / abs(D_full) if abs(D_full) > 1e-9 else float("nan")
        nd = statistics.median([int(byp[p]["BLOOD"]["ndrop%02d" % round(f * 100)])
                                for p in usable])
        curve.append((f, Dt, r, nd))
        print("   %6.2f %+12.3f %10.3f %14d" % (f, Dt, r, nd))
    if not curve:
        sys.exit("STOP: the trim curve is empty; cannot evaluate S2.")
    ratio, D_trim, f_at = min((c[2], c[1], c[0]) for c in curve)
    print("\n   minimum ratio = %.3f at f = %.2f  (D_trim %+.3f)" % (ratio, f_at, D_trim))
    if D_full * D_trim < 0:
        print("   NOTE: D_trim has the OPPOSITE SIGN to D_full. The removed cells did not")
        print("   merely contribute to the compartment difference, they REVERSED it -- the")
        print("   remaining cells run the other way. Report this explicitly.")
    print("   A minority subset gives a STEEP fall once f passes its share of expressors.")
    print("   A broad shift gives a nearly FLAT curve, because trimming both compartments")
    print("   alike leaves their difference almost unchanged.")
    if math.isnan(ratio):
        s2 = "indeterminate"
    elif ratio <= S2_SUBSET_MAX:
        s2 = "subset"
    elif ratio >= S2_BROAD_MIN:
        s2 = "broad"
    else:
        s2 = "indeterminate"
    print("   -> S2 %s" % {"subset": "favours the SUBSET mechanism (min ratio <= %.1f)" % S2_SUBSET_MAX,
                           "broad": "REJECTS the subset mechanism (min ratio >= %.1f): the"
                                    " shift survives trimming at every f" % S2_BROAD_MIN,
                           "indeterminate": "is INDETERMINATE (min ratio between %.1f and %.1f)"
                                            % (S2_SUBSET_MAX, S2_BROAD_MIN)}[s2])

    # ---- S3: markers, blood only -------------------------------------------
    print("\n## S3 (secondary): markers in the high-FCGR3A decile vs remaining expressors,")
    print("   BLOOD only. CD14 is excluded: it is in the classifier, so it is circular.")
    res3 = []
    for g in S3_MARKERS:
        d = []
        for p in included:
            hi = num(byp[p]["BLOOD"], "hi_" + g)
            rest = num(byp[p]["BLOOD"], "rest_" + g)
            if not (math.isnan(hi) or math.isnan(rest)):
                d.append(hi - rest)
        if len(d) < 5:
            res3.append((g, len(d), float("nan"), float("nan"), float("nan"))); continue
        W, p, _, _ = signrank_exact(d)
        res3.append((g, len(d), p, dz(d), statistics.fmean(d)))
    ok = [r for r in res3 if not math.isnan(r[2])]
    adj = bh([r[2] for r in ok]) if ok else []
    amap = {r[0]: a for r, a in zip(ok, adj)}
    print("\n   %-9s %-14s %4s %10s %9s %9s  %s"
          % ("gene", "class", "n", "hi-rest", "p", "p_BH", "verdict"))
    for g, nn, p, d, m in res3:
        cls = "non-classical" if g in NONCLASSICAL else "classical"
        if math.isnan(p):
            print("   %-9s %-14s %4d %10s %9s %9s  too few patients" % (g, cls, nn, "-", "-", "-"))
            continue
        pa = amap[g]
        print("   %-9s %-14s %4d %+10.3f %9s %9s  %s"
              % (g, cls, nn, m, fp(p), fp(pa), verdict(m, S3_TRIVIAL, S3_SUBSTANTIVE, d, pa)))
    nc_up = [g for g, nn, p, d, m in res3
             if g in NONCLASSICAL and not math.isnan(p)
             and m >= S3_SUBSTANTIVE and amap.get(g, 1) < ALPHA]
    cl_dn = [g for g, nn, p, d, m in res3
             if g in CLASSICAL and not math.isnan(p)
             and m <= -S3_SUBSTANTIVE and amap.get(g, 1) < ALPHA]
    print("\n   non-classical markers substantively UP in the high decile: %s"
          % (", ".join(nc_up) or "none"))
    print("   classical markers substantively DOWN in the high decile:    %s"
          % (", ".join(cl_dn) or "none"))

    # ---- verdict table, prereg section 7 -----------------------------------
    print("\n" + "=" * 78)
    print("## CONCLUSION, per the frozen table in prereg section 7")
    if s1_subset and s2 == "subset":
        concl = ("CONSISTENT WITH the subset mechanism. Reported as consistent, NEVER as\n"
                 "   confirmed -- the hypothesis came from this data (section 0).")
    elif s1_null and s2 == "broad":
        concl = ("Subset mechanism REJECTED. The FCGR3A fall is a BROAD per-cell shift\n"
                 "   across the myeloid compartment, not a minority subset.")
    else:
        concl = ("INDETERMINATE: S1 and S2 do not agree. Both numbers reported above;\n"
                 "   no mechanism is adopted.")
    print("   S1 = %s | S2 = %s" % ("subset" if s1_subset else "null" if s1_null else "equivocal", s2))
    print("   -> %s" % concl)
    print("\n   THE STAGE 3 RESULT IS UNCHANGED either way: FCGR3A is 1.64-fold lower in")
    print("   tumour myeloid cells at p(BH) = 0.0152. Stage 4 decides the interpretation,")
    print("   not the finding (prereg section 7).")
    print("\n   No HPV analysis was performed, by design (prereg section 9).")
    print("=" * 78)


if __name__ == "__main__":
    main()
