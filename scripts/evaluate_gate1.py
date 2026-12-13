#!/usr/bin/env python3
"""Evaluate Gate 0 criteria G0.2 and G0.3 against the Stage 1 audit output.

Thresholds are hard-coded from STAGE0.md section 0 as frozen before the audit ran.
They are NOT parameters. If a threshold here disagrees with STAGE0.md, that is a bug
in this script, not licence to change the threshold.

Usage:
  python -I evaluate_gate1.py <audit.tsv> <patient_metadata.tsv>      # gse139324
  python -I evaluate_gate1.py <audit.tsv> --cohort gse182227          # gse182227
  python -I evaluate_gate1.py <audit.tsv> --cohort gse226620          # gse226620
"""
import sys, csv, collections

# ---- frozen thresholds, STAGE0.md section 0 -------------------------------
G02_MIN_ASC         = 20     # ASCs per patient
G03_MIN_CELLS       = 100    # cells of a type, per patient
G03_MIN_FRAC_PER_ARM = 0.75  # fraction of patients in EACH arm
G03_GENES           = ("FCGR2A", "FCGR2B", "FCGR3A")
TYPES               = ("MONO_MAC", "NK", "ASC", "B")

# G0.2's counts, per cohort.
#
# gse139324: literally as frozen in STAGE0.md section 0 -- >=14 of 18 HPV-,
#   >=6 of 8 HPV+.
# gse182227: STAGE0.md section 0 named counts for the discovery cohort's arm
#   sizes only, so the counts for an 11/5 cohort had to be derived. The rule
#   chosen is >=75% of patients in each arm, rounded up: 0.75*5 -> 4 of 5 HPV-,
#   0.75*11 -> 9 of 11 HPV+. 75% is not a new number; it is the figure G0.3
#   already uses, and it is the closest single rule to G0.2's two original
#   fractions (77.8% and 75.0%). PRE-REGISTERED 2026-12-11, before the
#   GSE182227 matrix was read: no cell count from that cohort existed when
#   this was written. See CHANGELOG D-5.
import math
# gse226620: same >=75%-per-arm rule, arms of 6 and 14 -> 5 of 6 and 11 of 14.
#   PRE-REGISTERED in STAGE0_REENTRY.md section 5.4 BEFORE the tar was downloaded.
#   The arm sizes there were first recorded wrongly as 10/20 by double-counting
#   TCR-only GSM records; corrected to 6/14 (CHANGELOG D-7) still before download.
#   The RULE never moved -- only the denominators were wrong.
G02_COUNTS = {
    "gse139324": {"HPV-": (14, 18), "HPV+": (6, 8)},
    "gse182227": {"HPV-": (math.ceil(0.75 * 5), 5), "HPV+": (math.ceil(0.75 * 11), 11)},
    "gse226620": {"HPV-": (math.ceil(0.75 * 6), 6), "HPV+": (math.ceil(0.75 * 14), 14)},
}

# GSE226620 HPV status, read from the GEX records only on 2026-12-11.
# TRAP (CHANGELOG D-7): the series' TCR records still carry PRE-correction labels
# and contradict these for P27 and P28. Never join HPV status via a TCR record.
# Only the 20 gene-expression libraries appear here; the 10 TCR libraries are the
# same patients again and carry no matrices.
HPV_226620 = {
    "HPV01": "HPV+", "HPV02": "HPV+", "HPV03": "HPV+", "HPV04": "HPV+",
    "HPV05": "HPV+", "HPV06": "HPV-", "HPV07": "HPV-", "HPV08": "HPV+",
    "HPV09": "HPV-", "HPV10": "HPV-", "P18": "HPV+", "P20": "HPV+",
    "P23": "HPV+", "P25": "HPV+", "P27": "HPV+", "P28": "HPV+",
    "P29": "HPV+", "P30": "HPV-", "P31": "HPV+", "P32": "HPV-",
}


def load_139324(audit, meta):
    hpv = {}
    for r in csv.DictReader(open(meta, encoding="utf8"), delimiter="\t"):
        hpv[r["patient"]] = r["hpv_status"]
    rows = list(csv.DictReader(open(audit, encoding="utf8"), delimiter="\t"))
    til = {}
    for r in rows:
        s = r["sample"]
        if not s.startswith("HNSCC_") or not s.endswith("_TIL"):
            continue
        pat = "_".join(s.split("_")[:2])
        til[pat] = r
    return til, hpv, rows


def load_182227(audit):
    """One row per patient already, tumour-only, with hpv_status in the table."""
    rows = list(csv.DictReader(open(audit, encoding="utf8"), delimiter="\t"))
    til = {r["patient"]: r for r in rows}
    hpv = {r["patient"]: r["hpv_status"] for r in rows}
    return til, hpv, rows


def load_226620(audit):
    """One row per tumour sample; HPV comes from HPV_226620, not from the file.

    The R audit script has no HPV column, so status is joined here by sample
    title. Any title not in HPV_226620 is a hard error: a silent miss would
    drop a patient from an arm and change the denominator.
    """
    rows = list(csv.DictReader(open(audit, encoding="utf8"), delimiter="\t"))
    til, hpv = {}, {}
    unknown = []
    for r in rows:
        s = r["sample"]
        if s not in HPV_226620:
            unknown.append(s)
            continue
        til[s] = r
        hpv[s] = HPV_226620[s]
    if unknown:
        sys.exit("FAIL: samples with no HPV label: %s\n"
                 "      Expected the 20 GEX titles of GSE226620. Refusing to guess."
                 % ", ".join(sorted(unknown)))
    missing = sorted(set(HPV_226620) - set(til))
    if missing:
        sys.exit("FAIL: %d expected samples absent from the audit: %s"
                 % (len(missing), ", ".join(missing)))
    return til, hpv, rows


def key_226620(x):
    """Sort HPV01..HPV10 before P18..P32, numerically within each."""
    s = x[0]
    return (0, int(s[3:])) if s.startswith("HPV") else (1, int(s[1:]))


def main():
    if "--cohort" in sys.argv:
        cohort = sys.argv[sys.argv.index("--cohort") + 1]
    else:
        cohort = "gse139324"
    if cohort not in G02_COUNTS:
        sys.exit("FAIL: unknown cohort %r, expected one of %s"
                 % (cohort, sorted(G02_COUNTS)))
    if cohort == "gse139324":
        til, hpv, rows = load_139324(sys.argv[1], sys.argv[2])
        key = lambda x: int(x[0].split("_")[1])
    elif cohort == "gse226620":
        til, hpv, rows = load_226620(sys.argv[1])
        key = key_226620
    else:
        til, hpv, rows = load_182227(sys.argv[1])
        key = lambda x: int(x[0][2:])
    counts = G02_COUNTS[cohort]
    print("== cohort: %s" % cohort)

    arms = {"HPV-": [], "HPV+": []}
    for p, r in til.items():
        arms[hpv[p]].append((p, r))
    for a in arms:
        arms[a].sort(key=key)
    for a in ("HPV-", "HPV+"):
        want = counts[a][1]
        if len(arms[a]) != want:
            sys.exit("FAIL: %s arm has %d patients, expected %d for cohort %s"
                     % (a, len(arms[a]), want, cohort))

    print("== inputs")
    print("   audit rows: %d (all samples)   TIL patients: %d" % (len(rows), len(til)))
    print("   arms: HPV- n=%d, HPV+ n=%d" % (len(arms["HPV-"]), len(arms["HPV+"])))

    # ---- G0.2 -------------------------------------------------------------
    print("\n== G0.2  ASC >= %d per patient" % G02_MIN_ASC)
    g02 = {}
    for a in ("HPV-", "HPV+"):
        vals = [(p, int(r["n_ASC"])) for p, r in arms[a]]
        ok = [p for p, v in vals if v >= G02_MIN_ASC]
        need = counts[a][0]
        g02[a] = (len(ok), len(vals), need, len(ok) >= need)
        print("   %s: %d of %d reach >=%d  (need >=%d)  -> %s"
              % (a, len(ok), len(vals), G02_MIN_ASC, need, "MET" if g02[a][3] else "NOT MET"))
        print("      counts: %s" % ", ".join("%s=%d" % (p, v) for p, v in vals))
    G02_MET = all(v[3] for v in g02.values())
    print("   G0.2 overall: %s" % ("MET" if G02_MET else "NOT MET"))

    # ---- G0.3 -------------------------------------------------------------
    print("\n== G0.3  >=%d cells of type AND non-zero detection of %s, in >=%.0f%% of EACH arm"
          % (G03_MIN_CELLS, "/".join(G03_GENES), G03_MIN_FRAC_PER_ARM * 100))
    g03 = {}
    for t in TYPES:
        per_arm = {}
        for a in ("HPV-", "HPV+"):
            qual = []
            for p, r in arms[a]:
                n = int(r["n_%s" % t])
                if n < G03_MIN_CELLS:
                    continue
                dets = []
                for g in G03_GENES:
                    v = r.get("det_%s_in_%s" % (g, t), "")
                    dets.append(v not in ("", "NA") and float(v) > 0)
                if all(dets):
                    qual.append(p)
            frac = len(qual) / len(arms[a])
            per_arm[a] = (len(qual), len(arms[a]), frac, frac >= G03_MIN_FRAC_PER_ARM)
        met = all(v[3] for v in per_arm.values())
        g03[t] = (per_arm, met)
        print("   %-9s HPV-: %2d/%2d (%4.0f%%) %-7s | HPV+: %d/%d (%4.0f%%) %-7s | -> %s"
              % (t,
                 per_arm["HPV-"][0], per_arm["HPV-"][1], per_arm["HPV-"][2] * 100,
                 "ok" if per_arm["HPV-"][3] else "FAIL",
                 per_arm["HPV+"][0], per_arm["HPV+"][1], per_arm["HPV+"][2] * 100,
                 "ok" if per_arm["HPV+"][3] else "FAIL",
                 "MET" if met else "NOT MET"))

    print("\n   per-patient cell counts by type (TIL):")
    for t in TYPES:
        for a in ("HPV-", "HPV+"):
            vals = [int(r["n_%s" % t]) for _, r in arms[a]]
            vals_s = sorted(vals)
            med = vals_s[len(vals_s) // 2]
            print("     %-9s %s  median=%4d  range=%d-%d" % (t, a, med, min(vals), max(vals)))

    # ---- verdict ----------------------------------------------------------
    mono, nk, asc = g03["MONO_MAC"][1], g03["NK"][1], g03["ASC"][1]
    print("\n== VERDICT, per the mapping frozen in STAGE1_CHECKPOINT_TEMPLATE.md section 8")
    print("   G0.2=%s  MONO_MAC=%s  NK=%s  ASC=%s"
          % (G02_MET, mono, nk, asc))
    if G02_MET and mono and nk:
        v = "PASS"
    elif G02_MET and mono and not nk:
        v = "PASS WITH CAUTION (NK dropped)"
    elif (not G02_MET) and mono:
        v = "PASS WITH CAUTION (FUT8 sub-analysis NOT EVALUABLE)"
    elif (not mono) and (nk or asc):
        v = "HOLD"
    else:
        v = "FAIL -> STOP"
    print("   >>> %s" % v)

    anyboth = [t for t in TYPES if g03[t][1]]
    print("\n   cell types meeting G0.3 in BOTH arms: %s" % (anyboth or "NONE"))


if __name__ == "__main__":
    main()
