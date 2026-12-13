#!/usr/bin/env python3
"""Stage 3, paired arm: the frozen test.

Applies STAGE3_PAIRED_PREREG.md sections 3-5 to the output of paired_pseudobulk.R.
Every threshold below is hard-coded FROM that document. They are not parameters and
there is no flag to change them. If a value here disagrees with the pre-registration,
that is a bug in this script, not licence to move the threshold.

Usage:
  python -I paired_test.py <paired_pseudobulk.tsv> <patient_metadata.tsv>
"""
import sys, csv, math, statistics, collections

# ---- frozen from STAGE3_PAIRED_PREREG.md ----------------------------------
CELL_TYPE       = "MONO_MAC"          # section 8: no other cell type
PRIMARY_GENES   = ("FCGR1A", "FCGR2A", "FCGR3A")   # BH across these three
SECONDARY_GENE  = "FCGR2B"            # tested separately, not pooled into BH
MIN_CELLS       = 100                 # in BOTH compartments (section 3)
EXPECTED_PAIRS  = 21                  # section 7: fewer -> stop and reconcile
ALPHA           = 0.05
P4_THRESHOLD    = 0.8                 # section 5, P4: |dz| >= 0.8 ...
P4_MIN_ABS_DIFF = 1.0                 # ... AND |mean diff| >= 1.0, per section 4.1
SUBSTANTIVE_DIFF = 1.0                # >= 2-fold on log2(CPM+1): substantive
TRIVIAL_DIFF     = 0.5                # <  1.41-fold: trivial WHATEVER the p-value
DZ_UNRELIABLE    = 10.0               # |dz| above this means degenerate variance
FCGR2B_BALANCE_FLOOR = 0.10           # section 7: below this the balance framing dies
BLOOD_FCGR2B_DETECTION = 0.041        # measured at Stage 2, for the mandatory caveat
N = statistics.NormalDist()


# ---- exact Wilcoxon signed-rank -------------------------------------------
def signrank_exact(diffs):
    """Two-sided exact p for the paired differences. Zeros are dropped (Wilcoxon).

    Returns (W_plus, p, n_used, n_zero_dropped).
    """
    nz = [d for d in diffs if d != 0.0]
    n_zero = len(diffs) - len(nz)
    n = len(nz)
    if n == 0:
        return 0.0, 1.0, 0, n_zero
    order = sorted(range(n), key=lambda i: abs(nz[i]))
    # average ranks over ties in |d|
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
    if n > 22:                      # normal approximation, with a note in the output
        mu = n * (n + 1) / 4.0
        sd = math.sqrt(n * (n + 1) * (2 * n + 1) / 24.0)
        z = (W - mu) / sd
        return W, 2 * (1 - N.cdf(abs(z))), n, n_zero
    # exact: enumerate every sign assignment over the observed ranks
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
    p = sum(v for w, v in cnt.items() if abs(w - mu) >= obs - 1e-9) / tot
    return W, min(1.0, p), n, n_zero


def dz(diffs):
    """Standardised mean paired difference. Positive = higher in TUMOUR."""
    if len(diffs) < 2:
        return float("nan")
    sd = statistics.stdev(diffs)
    return float("nan") if sd == 0 else statistics.fmean(diffs) / sd


def rb_paired(diffs):
    """Matched-pairs rank-biserial. Positive = higher in TUMOUR."""
    nz = [d for d in diffs if d != 0.0]
    if not nz:
        return 0.0
    W, _, n, _ = signrank_exact(nz)
    total = n * (n + 1) / 2.0
    return 2.0 * W / total - 1.0


def min_detectable_dz(n, target=0.80, alpha=0.05, nsim=6000, seed=19):
    """Smallest dz reaching `target` power. Reporting duty R0.2."""
    import random
    if n <= 22:
        cnt = collections.Counter()
        for mask in range(1 << n):
            cnt[sum(i + 1 for i in range(n) if mask >> i & 1)] += 1
        tot = sum(cnt.values())
        cum = 0
        lo = None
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
    adj = [0.0] * m
    prev = 1.0
    for rank, i in enumerate(reversed(order), start=1):
        k = m - rank + 1
        prev = min(prev, pvals[i] * m / k)
        adj[i] = min(1.0, prev)
    return adj


def fp(v):
    return ("%9.2e" % v) if v < 1e-4 else ("%9.4f" % v)


def magnitude_verdict(mean_diff, p_adj, d):
    """Section 4.1. A p-value alone cannot establish a compartment difference:
    signed-rank reaches its floor p on a consistent but trivial shift."""
    a = abs(mean_diff)
    notes = []
    if not math.isnan(d) and abs(d) > DZ_UNRELIABLE:
        notes.append("dz UNRELIABLE (degenerate variance)")
    if a < TRIVIAL_DIFF:
        notes.append("TRIVIAL (<%.2f log2, likely technical)" % TRIVIAL_DIFF)
    elif a < SUBSTANTIVE_DIFF:
        notes.append("consistent but SMALL (%.2f-%.2f log2)" % (TRIVIAL_DIFF, SUBSTANTIVE_DIFF))
    elif p_adj < ALPHA:
        notes.append("SUBSTANTIVE")
    return "; ".join(notes)


def main():
    pb, meta = sys.argv[1], sys.argv[2]
    hpv = {r["patient"]: r["hpv_status"]
           for r in csv.DictReader(open(meta, encoding="utf8"), delimiter="\t")}
    rows = [r for r in csv.DictReader(open(pb, encoding="utf8"), delimiter="\t")
            if r["cell_type"] == CELL_TYPE]
    if not rows:
        sys.exit("FAIL: no %s rows in %s" % (CELL_TYPE, pb))

    def paired(gene):
        """Returns (patients, diffs, detections, excluded) for one gene."""
        byp = {}
        for r in rows:
            if r["gene"] != gene:
                continue
            byp.setdefault(r["patient"], {})[r["compartment"]] = r
        pts, diffs, det, excl = [], [], [], []
        for p in sorted(byp, key=lambda x: int(x.split("_")[1])):
            d = byp[p]
            if "BLOOD" not in d or "TUMOUR" not in d:
                excl.append((p, "missing a compartment"))
                continue
            nb, nt = int(d["BLOOD"]["n_cells"]), int(d["TUMOUR"]["n_cells"])
            if nb < MIN_CELLS or nt < MIN_CELLS:
                excl.append((p, "cells %d/%d" % (nb, nt)))
                continue
            vb, vt = d["BLOOD"]["log2cpm1"], d["TUMOUR"]["log2cpm1"]
            if vb in ("", "NA") or vt in ("", "NA"):
                excl.append((p, "gene absent"))
                continue
            pts.append(p)
            diffs.append(float(vt) - float(vb))      # TUMOUR - BLOOD
            for c in ("BLOOD", "TUMOUR"):
                if d[c]["frac_detected"] not in ("", "NA"):
                    det.append((c, float(d[c]["frac_detected"])))
        return pts, diffs, det, excl

    print("=" * 78)
    print("Stage 3 paired arm -- frozen test per STAGE3_PAIRED_PREREG.md")
    print("Paired difference = TUMOUR - BLOOD.  Positive = higher in tumour.")
    print("=" * 78)

    # ---- pair-count reconciliation, section 7 ----------------------------
    pts0, _, _, excl0 = paired(PRIMARY_GENES[0])
    print("\n## complete pairs: %d (pre-registered expectation: %d)"
          % (len(pts0), EXPECTED_PAIRS))
    if excl0:
        print("   excluded: " + ", ".join("%s (%s)" % e for e in excl0))
    arm = collections.Counter(hpv[p] for p in pts0)
    print("   arms among the pairs: HPV- %d, HPV+ %d" % (arm["HPV-"], arm["HPV+"]))
    if len(pts0) != EXPECTED_PAIRS:
        sys.exit("\nSTOP: %d complete pairs, pre-registration says %d.\n"
                 "      STAGE3_PAIRED_PREREG.md section 7 requires reconciling this against\n"
                 "      STAGE1_CHECKPOINT.md BEFORE any test is run. Not proceeding."
                 % (len(pts0), EXPECTED_PAIRS))

    # ---- PRIMARY ---------------------------------------------------------
    print("\n## PRIMARY: %s, %s, BH across these %d tests"
          % (CELL_TYPE, "/".join(PRIMARY_GENES), len(PRIMARY_GENES)))
    res = []
    for g in PRIMARY_GENES:
        pts, diffs, det, _ = paired(g)
        W, p, n_used, n_zero = signrank_exact(diffs)
        res.append((g, len(diffs), p, dz(diffs), rb_paired(diffs),
                    statistics.fmean(diffs), n_zero,
                    statistics.fmean([v for c, v in det if c == "BLOOD"]),
                    statistics.fmean([v for c, v in det if c == "TUMOUR"])))
    adj = bh([r[2] for r in res])
    print("\n   %-8s %5s %10s %8s %9s %9s %8s %8s"
          % ("gene", "n", "mean diff", "dz", "p", "p_BH", "det_bld", "det_tum"))
    for (g, n, p, d, rb, md, nz, db, dt), pa in zip(res, adj):
        print("   %-8s %5d %+10.3f %+8.3f %s %s %8.3f %8.3f%s%s"
              % (g, n, md, d, fp(p), fp(pa), db, dt,
                 "  *" if pa < ALPHA else "",
                 "  [%d zero diffs dropped]" % nz if nz else ""))
    print("\n   section 4.1 magnitude verdicts (a p-value alone is NOT a difference):")
    for (g, n, p, d, rb, md, nz, db, dt), pa in zip(res, adj):
        print("     %-8s mean diff %+.3f log2 (%.2f-fold)  ->  %s"
              % (g, md, 2 ** abs(md), magnitude_verdict(md, pa, d) or "not significant"))

    mdz = min_detectable_dz(len(pts0))
    print("\n   R0.2 -- minimum detectable dz at 0.80 power, n=%d pairs: dz = %s"
          % (len(pts0), mdz))
    print("   Any non-significant result above is a BOUNDED NULL at that dz.")

    # ---- SECONDARY: FCGR2B, and the balance-framing decision -------------
    print("\n## SECONDARY: %s -- NOT pooled into the BH correction above" % SECONDARY_GENE)
    pts, diffs, det, _ = paired(SECONDARY_GENE)
    db = statistics.fmean([v for c, v in det if c == "BLOOD"]) if det else float("nan")
    dt = statistics.fmean([v for c, v in det if c == "TUMOUR"]) if det else float("nan")
    if len(diffs) >= 2:
        W, p, n_used, nz = signrank_exact(diffs)
        d2 = dz(diffs)
        print("   n=%d  mean diff %+.3f  dz %+.3f  p=%s" % (len(diffs),
              statistics.fmean(diffs), d2, fp(p).strip()))
    else:
        d2 = float("nan")
        print("   not evaluable: %d pairs" % len(diffs))
    print("   detection: blood %.3f (Stage 2 measured %.3f), tumour %.3f"
          % (db, BLOOD_FCGR2B_DETECTION, dt))
    print("\n   >>> PREDICTION P2 (blind): FCGR2B higher in tumour than blood")
    if not math.isnan(d2):
        print("       observed dz = %+.3f  ->  %s"
              % (d2, "SUPPORTED in direction" if d2 > 0 else "NOT SUPPORTED"))
    print("   >>> BALANCE-FRAMING DECISION, pre-registered section 7:")
    if dt >= FCGR2B_BALANCE_FLOOR:
        print("       tumour detection %.3f >= %.2f  ->  the activating:inhibitory balance"
              % (dt, FCGR2B_BALANCE_FLOOR))
        print("       becomes reportable, as a SECONDARY outcome only, quoting both rates.")
    else:
        print("       tumour detection %.3f < %.2f  ->  the balance framing is ABANDONED"
              % (dt, FCGR2B_BALANCE_FLOOR))
        print("       for this dataset. Report that as a result, not as a technical note.")

    # ---- P1 and P4 -------------------------------------------------------
    byg = {r[0]: r for r in res}
    print("\n## PREDICTIONS P1 and P4")
    r3a = byg.get("FCGR3A")
    if r3a:
        print("   P1 (CONFIRMATORY, not blind -- direction already seen in Stage 1 detection")
        print("       rates, so this cannot count as a successful blind prediction):")
        print("       FCGR3A higher in tumour -> observed dz = %+.3f  ->  %s"
              % (r3a[3], "as expected" if r3a[3] > 0 else "CONTRARY to expectation"))
    cand = [("FCGR3A", byg["FCGR3A"][3] if "FCGR3A" in byg else float("nan")),
            ("FCGR2B", d2)]
    best = max((abs(v), k) for k, v in cand if not math.isnan(v))
    # P4 needs BOTH |dz| >= 0.8 AND |mean diff| >= 1.0 (section 4.1 amendment)
    md_of = {"FCGR3A": byg["FCGR3A"][5] if "FCGR3A" in byg else float("nan"),
             "FCGR2B": statistics.fmean(diffs) if len(diffs) >= 2 else float("nan")}
    print("   P4: at least one of FCGR3A/FCGR2B shows |dz| >= %.1f AND |mean diff| >= %.1f log2"
          % (P4_THRESHOLD, P4_MIN_ABS_DIFF))
    holds = []
    for k, v in cand:
        m = md_of.get(k, float("nan"))
        if math.isnan(v) or math.isnan(m):
            continue
        ok = abs(v) >= P4_THRESHOLD and abs(m) >= P4_MIN_ABS_DIFF
        print("       %-8s |dz|=%.3f  |mean diff|=%.3f  ->  %s"
              % (k, abs(v), abs(m), "meets P4" if ok else "does not meet P4"))
        if ok:
            holds.append(k)
    print("       ->  %s" % ("P4 HOLDS (%s)" % ", ".join(holds) if holds else "P4 FALSIFIED"))
    if not holds:
        print("       Record the falsification in CHANGELOG.md with the observed maxima.")

    # ---- HPV: descriptive only, NO test ----------------------------------
    print("\n## HPV -- DESCRIPTIVE ONLY. No p-value is computed here.")
    print("   Section 6: only %d HPV+ patients have complete pairs, so the HPV x compartment"
          % arm["HPV+"])
    print("   interaction has ~0.00 power and is NOT answerable. Medians are shown so the")
    print("   reader can see the arms, not so they can be compared.")
    for g in PRIMARY_GENES + (SECONDARY_GENE,):
        pts, diffs, _, _ = paired(g)
        by = {"HPV-": [], "HPV+": []}
        for p, d in zip(pts, diffs):
            by[hpv[p]].append(d)
        print("   %-8s HPV- n=%2d median %+.3f | HPV+ n=%d median %+.3f"
              % (g, len(by["HPV-"]),
                 statistics.median(by["HPV-"]) if by["HPV-"] else float("nan"),
                 len(by["HPV+"]),
                 statistics.median(by["HPV+"]) if by["HPV+"] else float("nan")))

    print("\n" + "=" * 78)
    print("Thresholds above are frozen in STAGE3_PAIRED_PREREG.md. Changing one after")
    print("seeing this output requires a CHANGELOG.md deviation stating, first, the")
    print("direction it moves the result.")


if __name__ == "__main__":
    main()
