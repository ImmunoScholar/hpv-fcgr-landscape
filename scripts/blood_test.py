#!/usr/bin/env python3
"""Stage 2, blood arm: the frozen test.

Applies STAGE2_BLOOD_PREREG.md sections 3-5 to the output of blood_pseudobulk.R.
Every threshold below is hard-coded FROM that document. They are not parameters and
there is no flag to change them. If a value here disagrees with the pre-registration,
that is a bug in this script, not licence to move the threshold.

Usage:
  python -I blood_test.py <pseudobulk.tsv> <patient_metadata.tsv>
"""
import sys, csv, math, itertools, collections

# ---- frozen from STAGE2_BLOOD_PREREG.md -----------------------------------
PRIMARY_TYPE   = "MONO_MAC"
PRIMARY_GENES  = ("FCGR1A", "FCGR2A", "FCGR3A")      # section 4, three tests
SECONDARY_GENE = "FCGR2B"                            # reported with its detection rate
EXPLORATORY_TYPE = "NK"
MIN_CELLS      = 100       # section 3 inclusion rule
ALPHA          = 0.05
NOT_EVALUABLE  = ("B", "ASC")   # section 4: never reported as a null
FCGR2B_DETECTION_AT_STAGE1 = 0.031


# ---- exact two-sided Mann-Whitney -----------------------------------------
def mw_exact(x, y):
    """Returns (U_x, p_two_sided). Exact enumeration; ties get 0.5 credit."""
    n1, n2 = len(x), len(y)
    U = sum(1 for a in x for b in y if a > b) + 0.5 * sum(1 for a in x for b in y if a == b)
    # Exact null by enumerating which pooled ranks belong to group x. This is the
    # untied null: if the pooled sample contains ties (e.g. several patients with a
    # pseudobulk CPM of exactly 0 for a sparsely detected gene) the p-value is
    # mildly conservative. ties_present() below reports when that applies.
    cnt = collections.Counter()
    N = n1 + n2
    for c in itertools.combinations(range(N), n1):
        R = sum(i + 1 for i in c)
        cnt[R - n1 * (n1 + 1) / 2] += 1
    tot = sum(cnt.values())
    # two-sided p: mass at least as extreme as observed, measured from the mean
    mu = n1 * n2 / 2.0
    obs = abs(U - mu)
    p = sum(v for u, v in cnt.items() if abs(u - mu) >= obs - 1e-9) / tot
    return U, min(1.0, p)


def ties_present(x, y):
    pooled = x + y
    return len(set(pooled)) != len(pooled)


def rank_biserial(x, y):
    """x is the HPV- arm, y the HPV+ arm.

    SIGN CONVENTION, stated because it is easy to misread:
      POSITIVE  -> higher in HPV-
      NEGATIVE  -> higher in HPV+
      +/-1.000  -> complete separation of the two arms
    """
    n1, n2 = len(x), len(y)
    U = sum(1 for a in x for b in y if a > b) + 0.5 * sum(1 for a in x for b in y if a == b)
    return 2.0 * U / (n1 * n2) - 1.0


def min_detectable_d(n1, n2, target=0.80, alpha=0.05, nsim=4000, seed=3):
    """Smallest d (to 0.05) reaching `target` power. Reporting duty R0.2."""
    import random
    cnt = collections.Counter()
    N = n1 + n2
    for c in itertools.combinations(range(N), n1):
        R = sum(i + 1 for i in c)
        cnt[R - n1 * (n1 + 1) / 2] += 1
    tot = sum(cnt.values())
    cum = 0; lo = None
    for u in sorted(cnt):
        cum += cnt[u]
        if 2 * cum / tot <= alpha: lo = u
        else: break
    if lo is None:
        return None
    hi = n1 * n2 - lo
    rng = random.Random(seed)
    d = 0.0
    while d < 4.0:
        d += 0.05
        hits = 0
        for _ in range(nsim):
            a = [rng.gauss(0, 1) for _ in range(n1)]
            b = [rng.gauss(d, 1) for _ in range(n2)]
            U = sum(1 for p in a for q in b if p > q)
            if U <= lo or U >= hi: hits += 1
        if hits / nsim >= target:
            return round(d, 2)
    return None


def fp(v):
    """Format a p-value without collapsing small ones to 0.0000."""
    return ("%9.2e" % v) if v < 1e-4 else ("%9.4f" % v)


def bh(pvals):
    m = len(pvals)
    order = sorted(range(m), key=lambda i: pvals[i])
    adj = [0.0] * m
    prev = 1.0
    for rank, i in enumerate(reversed(order), start=1):
        k = m - rank + 1
        prev = min(prev, pvals[i] * m / k)
        adj[i] = min(1.0, prev)
    return adj


def main():
    pb, meta = sys.argv[1], sys.argv[2]
    hpv = {r["patient"]: r["hpv_status"]
           for r in csv.DictReader(open(meta, encoding="utf8"), delimiter="\t")}
    rows = list(csv.DictReader(open(pb, encoding="utf8"), delimiter="\t"))

    def series(cell_type, gene):
        out = {"HPV-": [], "HPV+": []}
        frac = []
        for r in rows:
            if r["cell_type"] != cell_type or r["gene"] != gene:
                continue
            if int(r["n_cells"]) < MIN_CELLS:
                continue
            v = r["log2cpm1"]
            if v in ("", "NA"):
                continue
            out[hpv[r["patient"]]].append(float(v))
            if r["frac_detected"] not in ("", "NA"):
                frac.append(float(r["frac_detected"]))
        return out, frac

    print("=" * 78)
    print("Stage 2 blood arm -- frozen test per STAGE2_BLOOD_PREREG.md")
    print("=" * 78)

    # ---- PRIMARY ---------------------------------------------------------
    print("\n## PRIMARY: %s, genes %s, BH across these %d tests"
          % (PRIMARY_TYPE, "/".join(PRIMARY_GENES), len(PRIMARY_GENES)))
    res = []
    for g in PRIMARY_GENES:
        s, frac = series(PRIMARY_TYPE, g)
        n1, n2 = len(s["HPV-"]), len(s["HPV+"])
        if n1 < 3 or n2 < 3:
            print("   %-8s NOT EVALUABLE (n=%d v %d)" % (g, n1, n2)); continue
        U, p = mw_exact(s["HPV-"], s["HPV+"])
        rb = rank_biserial(s["HPV-"], s["HPV+"])
        res.append((g, n1, n2, p, rb,
                    sum(s["HPV-"]) / n1, sum(s["HPV+"]) / n2,
                    sum(frac) / len(frac) if frac else float("nan"),
                    ties_present(s["HPV-"], s["HPV+"])))
    if res:
        adj = bh([r[3] for r in res])
        print("\n   %-8s %6s %10s %10s %9s %9s %8s %8s"
              % ("gene", "n(-/+)", "mean HPV-", "mean HPV+", "p", "p_BH", "rank-bis", "det"))
        print("   (rank-bis: positive = higher in HPV-, negative = higher in HPV+,")
        print("    +/-1.000 = complete separation)")
        for (g, n1, n2, p, rb, m1, m2, fr, tie), pa in zip(res, adj):
            print("   %-8s %2d/%-3d %10.3f %10.3f %s %s %8.3f %8.3f%s%s"
                  % (g, n1, n2, m1, m2, fp(p), fp(pa), rb, fr,
                     "  *" if pa < ALPHA else "",
                     "  [ties: p is conservative]" if tie else ""))
        mdd = min_detectable_d(res[0][1], res[0][2])
        print("\n   R0.2 reporting duty -- minimum detectable effect at 0.80 power,")
        print("   n=%d v %d: d = %s. Any non-significant result above is a BOUNDED NULL"
              % (res[0][1], res[0][2], mdd))
        print("   at that d, not evidence of no difference.")
        viol = [r[0] for r in res if abs(r[4]) >= 0.555]   # |rank-bis| ~ d=1.0
        if viol:
            print("\n   !! prereg section 6 prediction ('effects will be small, d < 0.8')")
            print("      is FALSIFIED for: %s -- record this in CHANGELOG.md" % ", ".join(viol))

    # ---- SECONDARY -------------------------------------------------------
    print("\n## SECONDARY: %s -- NOT pooled into the BH correction above" % SECONDARY_GENE)
    s, frac = series(PRIMARY_TYPE, SECONDARY_GENE)
    n1, n2 = len(s["HPV-"]), len(s["HPV+"])
    fr = sum(frac) / len(frac) if frac else float("nan")
    if n1 >= 3 and n2 >= 3:
        U, p = mw_exact(s["HPV-"], s["HPV+"])
        rb = rank_biserial(s["HPV-"], s["HPV+"])
        print("   n=%d v %d  mean %.3f vs %.3f  p=%s  rank-bis=%.3f" % (n1, n2,
              sum(s["HPV-"]) / n1, sum(s["HPV+"]) / n2, fp(p).strip(), rb))
    print("   MANDATORY CAVEAT: mean FCGR2B detection in these monocytes is %.3f"
          % fr)
    print("   (%.3f was measured at Stage 1). It is the only inhibitory receptor, so any"
          % FCGR2B_DETECTION_AT_STAGE1)
    print("   activating:inhibitory RATIO rests on it and must quote this rate in the")
    print("   same sentence. No ratio is a primary outcome.")

    # ---- EXPLORATORY -----------------------------------------------------
    print("\n## EXPLORATORY: %s -- G0.3 not met (11/18 and 5/8); separate from primary"
          % EXPLORATORY_TYPE)
    for g in PRIMARY_GENES:
        s, frac = series(EXPLORATORY_TYPE, g)
        n1, n2 = len(s["HPV-"]), len(s["HPV+"])
        if n1 < 3 or n2 < 3:
            print("   %-8s NOT EVALUABLE (n=%d v %d)" % (g, n1, n2)); continue
        U, p = mw_exact(s["HPV-"], s["HPV+"])
        print("   %-8s n=%2d/%-2d  p=%s  rank-bis=%.3f   [EXPLORATORY, not BH-corrected]"
              % (g, n1, n2, fp(p).strip(), rank_biserial(s["HPV-"], s["HPV+"])))

    # ---- NOT EVALUABLE ---------------------------------------------------
    print("\n## DECLARED NOT EVALUABLE at pre-registration (section 4)")
    print("   Reported as not evaluable, NEVER as a null. The counts below are printed so")
    print("   that a disagreement with the pre-registration is visible rather than silent.")
    for ct in NOT_EVALUABLE:
        s, _ = series(ct, PRIMARY_GENES[0])
        n1, n2 = len(s["HPV-"]), len(s["HPV+"])
        ok = n1 >= 3 and n2 >= 3
        print("   %-5s patients meeting the %d-cell rule: HPV- %d, HPV+ %d  -> %s"
              % (ct, MIN_CELLS, n1, n2,
                 "as expected, NOT EVALUABLE" if not ok else
                 "*** CONTRADICTS THE PRE-REGISTRATION ***"))
        if ok:
            print("         Stage 1 measured 0/18 HPV- for B and 0/26 for ASC at this rule.")
            print("         Do NOT simply start testing this cell type: that would be adding a")
            print("         hypothesis after seeing the data. Investigate why the counts differ")
            print("         from Stage 1 and log it in CHANGELOG.md before deciding.")

    print("\n" + "=" * 78)
    print("Thresholds above are frozen in STAGE2_BLOOD_PREREG.md. Changing one after")
    print("seeing this output requires a CHANGELOG.md deviation stating, first, the")
    print("direction it moves the result.")


if __name__ == "__main__":
    main()
