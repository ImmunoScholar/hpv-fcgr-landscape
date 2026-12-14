#!/usr/bin/env python3
"""Build the per-patient metadata table that every downstream stage joins to.

Joins Cillo et al. Table S1 to the GEO GSM metadata for GSE139324 and emits one
row per patient with the normalised site classification used by the subsite
sensitivity analysis (STAGE0.md section 6.1).

Reads only metadata. No expression data, no biology, no testing.

Usage:
  python -I make_patient_metadata.py <table_s1.xlsx> <gse139324_gsm_metadata.txt> <out.tsv>
"""
import sys, re
import openpyxl

# Normalised site map. Raw values in Table S1 are free text and include the typo
# "Mandable" and inconsistent casing (STAGE0.md fact 29), so grouping is done
# against this map and never against raw strings.
#
# site_class  : the confounded axis of STAGE0.md section 3.5
# sens_group  : the arm used by the section 6.1 sensitivity analysis
SITE_MAP = {
    "base of tongue":  ("oropharynx",     "oropharynx"),
    "tonsil":          ("oropharynx",     "oropharynx"),
    "tongue":          ("non-oropharynx", "tongue"),
    "floor of mouth":  ("non-oropharynx", "other_oral"),
    "buccal mucosa":   ("non-oropharynx", "other_oral"),
    "oral cavity":     ("non-oropharynx", "other_oral"),
    "lower gum":       ("non-oropharynx", "other_oral"),
    "mandable":        ("non-oropharynx", "other_oral"),   # sic: mandible
    "mandible":        ("non-oropharynx", "other_oral"),
    "larynx":          ("non-oropharynx", "laryngeal"),
    "supraglottis":    ("non-oropharynx", "laryngeal"),
}

# "Tongue" unqualified conventionally means ORAL tongue. In a p16+ patient it may
# be an under-specified base of tongue, so such rows are flagged rather than
# silently reclassified.
AMBIGUOUS = {"tongue"}


def norm(s):
    return re.sub(r"\s+", " ", str(s or "").strip()).lower()


def read_s1(path):
    ws = openpyxl.load_workbook(path, data_only=True, read_only=True).worksheets[0]
    rows = list(ws.iter_rows(values_only=True))
    hdr = [norm(c) for c in rows[0]]
    need = ("patient identifier", "tumor p16 status", "tumor site",
            "pathologic stage", "pathological node", "sex", "age")
    missing = [n for n in need if n not in hdr]
    if missing:
        raise SystemExit("FAIL: Table S1 is missing expected columns: %s" % missing)
    ix = {n: hdr.index(n) for n in need}
    out = {}
    for r in rows[1:]:
        pid = str(r[ix["patient identifier"]] or "").strip()
        if not pid.startswith("HNSCC_"):
            continue
        out[pid] = {
            "p16":   norm(r[ix["tumor p16 status"]]),
            "site":  str(r[ix["tumor site"]] or "").strip(),
            "stage": str(r[ix["pathologic stage"]] or "").strip().upper(),
            "node":  str(r[ix["pathological node"]] or "").strip().upper(),
            "sex":   str(r[ix["sex"]] or "").strip(),
            "age":   r[ix["age"]],
        }
    return out


def read_geo(path):
    txt = open(path, encoding="utf8", errors="replace").read()
    hpv, samples = {}, {}
    for blk in txt.split("^SAMPLE")[1:]:
        m = re.search(r"!Sample_title = (.+)", blk)
        h = re.search(r"hpv_status: (\S+)", blk)
        g = re.search(r"!Sample_geo_accession = (\S+)", blk)
        if not m or not h:
            continue
        title = m.group(1).strip()
        if not title.startswith("HNSCC_"):
            continue
        pat = "_".join(title.split("_")[:2])
        status = "HPV+" if "positive" in h.group(1).lower() else "HPV-"
        if pat in hpv and hpv[pat] != status:
            raise SystemExit("FAIL: %s has conflicting HPV status" % pat)
        hpv[pat] = status
        samples.setdefault(pat, []).append((title, g.group(1) if g else ""))
    return hpv, samples


def main():
    s1_path, geo_path, out_path = sys.argv[1], sys.argv[2], sys.argv[3]
    s1 = read_s1(s1_path)
    hpv, samples = read_geo(geo_path)

    only_s1, only_geo = set(s1) - set(hpv), set(hpv) - set(s1)
    if only_s1 or only_geo:
        raise SystemExit("FAIL: join is not complete. only_s1=%s only_geo=%s"
                         % (sorted(only_s1), sorted(only_geo)))

    disc = [p for p in s1 if ("HPV+" if s1[p]["p16"] == "p16+" else "HPV-") != hpv[p]]
    if disc:
        raise SystemExit("FAIL: p16 and GEO hpv_status disagree for %s" % disc)

    unmapped = sorted({norm(s1[p]["site"]) for p in s1} - set(SITE_MAP))
    if unmapped:
        raise SystemExit("FAIL: unmapped Tumor site values, extend SITE_MAP: %s" % unmapped)

    cols = ["patient", "hpv_status", "p16_status", "tumor_site_raw", "site_class",
            "sens_group", "site_ambiguous", "stage", "node", "sex", "age",
            "n_samples", "sample_titles"]
    rows = []
    for p in sorted(s1, key=lambda x: int(x.split("_")[1])):
        n = norm(s1[p]["site"])
        site_class, sens_group = SITE_MAP[n]
        titles = sorted(t for t, _ in samples.get(p, []))
        rows.append([p, hpv[p], s1[p]["p16"], s1[p]["site"], site_class, sens_group,
                     "yes" if n in AMBIGUOUS else "no",
                     s1[p]["stage"], s1[p]["node"], s1[p]["sex"], s1[p]["age"],
                     len(titles), ";".join(titles)])

    with open(out_path, "w", encoding="utf8", newline="") as fh:
        fh.write("\t".join(cols) + "\n")
        for r in rows:
            fh.write("\t".join("" if v is None else str(v) for v in r) + "\n")

    print("wrote %s : %d patients" % (out_path, len(rows)))
    print("  join 26/26, p16 vs GEO concordant, all sites mapped")

    import collections
    print("\n  site_class x hpv_status:")
    t = collections.Counter((r[4], r[1]) for r in rows)
    for sc in ("oropharynx", "non-oropharynx"):
        print("    %-16s HPV- %2d  HPV+ %2d" % (sc, t[(sc, "HPV-")], t[(sc, "HPV+")]))

    print("\n  sens_group within the HPV- arm (section 6.1):")
    sg = collections.Counter(r[5] for r in rows if r[1] == "HPV-")
    for k in ("tongue", "other_oral", "laryngeal", "oropharynx"):
        if sg[k]:
            print("    %-12s %d" % (k, sg[k]))
    print("    -> primary contrast  tongue(%d) vs other_oral(%d)" % (sg["tongue"], sg["other_oral"]))
    print("    -> secondary         tongue(%d) vs all other HPV-(%d)"
          % (sg["tongue"], sum(sg.values()) - sg["tongue"]))

    amb = [r[0] for r in rows if r[6] == "yes" and r[1] == "HPV+"]
    if amb:
        print("\n  WARNING: HPV+ patient(s) with unqualified 'Tongue' site: %s" % amb)
        print("  May be under-specified base of tongue. See STAGE0.md fact 29.")


if __name__ == "__main__":
    main()
