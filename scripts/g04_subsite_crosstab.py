#!/usr/bin/env python3
"""Gate 0 criterion G0.4, first half: HPV status x anatomical subsite in GSE139324.

Joins Cillo et al. Table S1 (clinical characteristics) to the GEO GSM metadata and
prints the crosstab, plus a concordance check between the two independent HPV
calls (Table S1 `Tumor p16 status` vs GEO `hpv_status`).

Reads only metadata. No expression data, no biology.

Usage:
  python -I g04_subsite_crosstab.py <table_s1.xlsx> <gse139324_gsm_metadata.txt>
"""
import sys, re, collections
import openpyxl

# Subsites that are anatomically oropharyngeal. Base of tongue and tonsil are the
# canonical HPV-associated sites. "Tongue" unqualified conventionally means ORAL
# tongue (oral cavity), so it is NOT counted as oropharyngeal -- but it is flagged,
# because in a p16+ patient it may be an under-specified base-of-tongue record.
OROPHARYNX = {"base of tongue", "tonsil", "oropharynx", "soft palate"}
AMBIGUOUS = {"tongue"}


def norm(s):
    return re.sub(r"\s+", " ", str(s or "").strip()).lower()


def read_s1(path):
    wb = openpyxl.load_workbook(path, data_only=True, read_only=True)
    ws = wb.worksheets[0]
    rows = list(ws.iter_rows(values_only=True))
    hdr = [norm(c) for c in rows[0]]
    ix = {name: hdr.index(name) for name in
          ("patient identifier", "tumor p16 status", "tumor site")}
    out = {}
    for r in rows[1:]:
        pid = str(r[ix["patient identifier"]] or "").strip()
        if not pid.startswith("HNSCC_"):
            continue
        out[pid] = {
            "p16": norm(r[ix["tumor p16 status"]]),
            "site": str(r[ix["tumor site"]] or "").strip(),
        }
    return out


def read_geo(path):
    """Parse GSM blocks -> {patient: hpv_status} from TIL samples."""
    txt = open(path, encoding="utf8", errors="replace").read()
    out = {}
    for blk in txt.split("^SAMPLE")[1:]:
        m = re.search(r"!Sample_title = (.+)", blk)
        if not m:
            continue
        title = m.group(1).strip()
        h = re.search(r"hpv_status: (\S+)", blk)
        if not h or not title.startswith("HNSCC_"):
            continue
        pat = "_".join(title.split("_")[:2])  # HNSCC_17_TIL -> HNSCC_17
        status = "HPV+" if "positive" in h.group(1).lower() else "HPV-"
        if pat in out and out[pat] != status:
            raise SystemExit("FAIL: %s has conflicting HPV status across samples" % pat)
        out[pat] = status
    return out


def main():
    s1 = read_s1(sys.argv[1])
    geo = read_geo(sys.argv[2])

    print("== join integrity")
    print("   Table S1 HNSCC patients : %d" % len(s1))
    print("   GEO HNSCC patients      : %d" % len(geo))
    only_s1 = sorted(set(s1) - set(geo))
    only_geo = sorted(set(geo) - set(s1))
    print("   only in S1  : %s" % (only_s1 or "none"))
    print("   only in GEO : %s" % (only_geo or "none"))
    shared = sorted(set(s1) & set(geo), key=lambda p: int(p.split("_")[1]))
    print("   joined      : %d" % len(shared))

    print("\n== HPV call concordance (Table S1 p16 vs GEO hpv_status)")
    disc = []
    for p in shared:
        s1c = "HPV+" if s1[p]["p16"] == "p16+" else "HPV-"
        if s1c != geo[p]:
            disc.append((p, s1[p]["p16"], geo[p]))
    print("   discordant: %s" % (disc or "none -- the two sources agree on all %d" % len(shared)))

    print("\n== subsite by HPV status")
    bysite = collections.defaultdict(lambda: collections.Counter())
    for p in shared:
        bysite[s1[p]["site"]][geo[p]] += 1
    print("   %-18s %6s %6s" % ("subsite", "HPV-", "HPV+"))
    for site in sorted(bysite, key=lambda s: (-sum(bysite[s].values()), s)):
        print("   %-18s %6d %6d" % (site, bysite[site]["HPV-"], bysite[site]["HPV+"]))

    print("\n== collapsed: oropharyngeal vs not")
    tab = collections.Counter()
    flagged = []
    for p in shared:
        n = norm(s1[p]["site"])
        if n in OROPHARYNX:
            cls = "oropharynx"
        elif n in AMBIGUOUS:
            cls = "non-oropharynx"
            flagged.append((p, s1[p]["site"], geo[p]))
        else:
            cls = "non-oropharynx"
        tab[(cls, geo[p])] += 1
    print("   %-18s %6s %6s" % ("", "HPV-", "HPV+"))
    for cls in ("oropharynx", "non-oropharynx"):
        print("   %-18s %6d %6d" % (cls, tab[(cls, "HPV-")], tab[(cls, "HPV+")]))

    a = tab[("oropharynx", "HPV+")]; b = tab[("oropharynx", "HPV-")]
    c = tab[("non-oropharynx", "HPV+")]; d = tab[("non-oropharynx", "HPV-")]
    print("\n   Fisher exact 2x2 on [[%d,%d],[%d,%d]]:" % (a, b, c, d))
    try:
        from math import comb
        n = a + b + c + d
        def p_tab(a_):
            b_ = (a + b) - a_; c_ = (a + c) - a_; d_ = n - a_ - b_ - c_
            if min(a_, b_, c_, d_) < 0: return 0.0
            return (comb(a + b, a_) * comb(c + d, c_)) / comb(n, a + c)
        p0 = p_tab(a)
        pv = sum(p_tab(x) for x in range(0, min(a + b, a + c) + 1) if p_tab(x) <= p0 + 1e-12)
        print("   two-sided p = %.3g" % pv)
    except Exception as e:
        print("   (could not compute: %s)" % e)

    print("\n   unqualified 'Tongue' records, classified non-oropharyngeal but ambiguous:")
    for p, site, st in flagged:
        print("     %-10s %-16s %s" % (p, site, st))

    zero = [k for k in (("oropharynx", "HPV-"), ("non-oropharynx", "HPV+")) if tab[k] == 0]
    print("\n== VERDICT")
    if zero:
        print("   Empty cell(s): %s" % ", ".join("%s/%s" % k for k in zero))
        print("   HPV status is NOT separable from subsite in this cohort.")
        print("   G0.4 first half: FAIL. No adjustment is possible -- there is no overlap")
        print("   to adjust over. Report every GSE139324 HPV contrast as confounded.")
    else:
        print("   Both off-diagonal cells non-empty; partial separation. Quantify and report.")


if __name__ == "__main__":
    main()
