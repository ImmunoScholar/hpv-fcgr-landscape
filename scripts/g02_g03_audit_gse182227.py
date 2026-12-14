#!/usr/bin/env python3
"""G0.2 / G0.3 recoverability audit for GSE182227 (CHANGELOG D-2).

GSE182227 ships ONE merged matrix for all 24 samples; sample identity lives only in the
barcode prefix. The GSE139324 loader reads per-GSM triplets and cannot read this layout,
so this is a second loader, deliberately matching the first one's semantics exactly:

  * symbols collapsed by summing duplicates, then a permissive feature floor (default 200
    distinct SYMBOLS, not rows) and no mito filter and no upper bound;
  * identical marker rules and identical det / det_any / det_none semantics;
  * identical output columns, so the two cohorts' tables can be concatenated.

It streams the .mtx.gz once instead of loading it. The matrix is ~540 MB gzipped and would
need many GB as a sparse object; nothing here needs the matrix itself, only per-cell
detection of ~28 genes and a per-cell count of detected symbols.

Thresholds live in STAGE0.md section 0 and are NOT evaluated here. This script produces
counts. Pass its output to scripts/evaluate_gate1.py.

Usage:
  python -I g02_g03_audit_gse182227.py <dir_with_the_three_files> <out_tsv> [min_genes]

Expects in that directory, as scripts/stage1_fetch.sh leaves them:
  barcodes.txt.gz   genes.txt.gz   OPSCC.mtx.gz
"""
import sys, os, gzip, csv, statistics
from array import array

# ---- marker definitions: IDENTICAL to g02_g03_recoverability_audit.R -------
MK = {
    "asc_pos":  ["MZB1", "XBP1", "JCHAIN"],
    "asc_any":  ["PRDM1", "SDC1"],
    "asc_neg":  ["MS4A1", "CD19"],
    "b_pos":    ["MS4A1", "CD79A"],
    "b_neg":    ["MZB1"],
    "mono_pos": ["LYZ"],
    "mono_any": ["CD68", "CD14"],
    "nk_pos":   ["NKG7", "GNLY", "KLRD1"],
    "nk_neg":   ["CD3E"],
}
FCGR  = ["FCGR1A", "FCGR2A", "FCGR2B", "FCGR3A", "FCGR3B"]
GLYCO = ["FUT8", "B4GALT1", "ST6GAL1", "MGAT1", "MGAT2", "MGAT3", "MAN2A1", "MAN2A2"]
TYPES = ["ASC", "B", "MONO_MAC", "NK"]

# ---- measured facts, STAGE0.md section 1 and section 3.3 -------------------
N_BARCODES_EXPECTED = 70970
N_GENES_EXPECTED    = 33701

# Per-prefix cell counts measured at Gate 0 (STAGE0.md 3.3). Used as a DATA
# ASSERTION: if the barcode parse here disagrees with the independently recorded
# counts, the parse is wrong and the script must stop.
PREFIX_CELLS = {
    "OP10": 7078, "OP8": 6964, "OP12": 6911, "OP33": 6800, "OP20": 6187,
    "OP9": 4029, "OP34": 4006, "OP34norm": 3226, "OP16": 3330, "OP5": 2664,
    "OP4": 2543, "OP9GEX": 2502, "OP4CD45P": 2463, "OP19": 2274,
    "OP14CD45P": 1961, "OP6CD45P": 1795, "OP6": 1474, "OP14": 1277,
    "OP17": 1163, "OP13": 744, "OP35norm": 635, "OP33norm": 412,
    "OP35BOT": 406, "OP35LN": 126,
}

# HPV status per patient, read from GEO sample characteristics
# ("hpv status: HPV+/HPV-"), saved at data/raw/GSE182227_gsm_metadata.txt.
# Consistent across every fraction of every patient; 11 HPV+ / 5 HPV-.
HPV = {
    "OP4": "HPV+", "OP5": "HPV+", "OP6": "HPV+", "OP9": "HPV+", "OP13": "HPV+",
    "OP14": "HPV+", "OP17": "HPV+", "OP20": "HPV+", "OP33": "HPV+",
    "OP34": "HPV+", "OP35": "HPV+",
    "OP8": "HPV-", "OP10": "HPV-", "OP12": "HPV-", "OP16": "HPV-", "OP19": "HPV-",
}

# Prefix -> (patient, tissue). Tissue decides inclusion in the primary tumour
# comparison.
#
# NOTE, and this CORRECTS STAGE0.md 3.3: that section said to exclude "norm, BOT
# and LN". OP35BOT is NOT a margin sample -- there is no bare "OP35" prefix, and
# GEO lists OP35's three samples as OP35-tumor, OP35-LN and OP35-normal. BOT is
# base of tongue, i.e. OP35's PRIMARY TUMOUR. Excluding it would delete OP35's
# tumour while keeping its normal and lymph node. BOT is therefore kept as tumour.
# Logged as CHANGELOG D-4.
PREFIX_MAP = {
    "OP4":       ("OP4",  "tumor"),      # OP4-CD45-
    "OP4CD45P":  ("OP4",  "tumor"),      # OP4-CD45+
    "OP5":       ("OP5",  "tumor"),
    "OP6":       ("OP6",  "tumor"),
    "OP6CD45P":  ("OP6",  "tumor"),
    "OP8":       ("OP8",  "tumor"),
    "OP9":       ("OP9",  "tumor"),
    "OP9GEX":    ("OP9",  "tumor"),
    "OP10":      ("OP10", "tumor"),
    "OP12":      ("OP12", "tumor"),
    "OP13":      ("OP13", "tumor"),
    "OP14":      ("OP14", "tumor"),
    "OP14CD45P": ("OP14", "tumor"),
    "OP16":      ("OP16", "tumor"),
    "OP17":      ("OP17", "tumor"),
    "OP19":      ("OP19", "tumor"),
    "OP20":      ("OP20", "tumor"),
    "OP33":      ("OP33", "tumor"),
    "OP33norm":  ("OP33", "adjacent_normal"),
    "OP34":      ("OP34", "tumor"),
    "OP34norm":  ("OP34", "adjacent_normal"),
    "OP35BOT":   ("OP35", "tumor"),       # primary tumour, base of tongue
    "OP35LN":    ("OP35", "lymph_node"),
    "OP35norm":  ("OP35", "adjacent_normal"),
}
INCLUDE_TISSUE = {"tumor"}


def die(msg):
    sys.stderr.write("FAIL: %s\n" % msg)
    sys.exit(1)


def read_lines(path):
    op = gzip.open if path.endswith(".gz") else open
    with op(path, "rt", encoding="utf8", errors="replace") as fh:
        return [ln.rstrip("\n") for ln in fh if ln.strip() != ""]


def main():
    if len(sys.argv) < 3:
        die("usage: python -I g02_g03_audit_gse182227.py <dir> <out_tsv> [min_genes]")
    d, out_tsv = sys.argv[1], sys.argv[2]
    min_genes = int(sys.argv[3]) if len(sys.argv) > 3 else 200

    f_bc  = os.path.join(d, "barcodes.txt.gz")
    f_gn  = os.path.join(d, "genes.txt.gz")
    f_mtx = os.path.join(d, "OPSCC.mtx.gz")
    for f in (f_bc, f_gn, f_mtx):
        if not os.path.isfile(f):
            die("missing input: %s" % f)

    # ---- genes -----------------------------------------------------------
    graw = read_lines(f_gn)
    if len(graw) != N_GENES_EXPECTED:
        die("genes file has %d rows, expected %d" % (len(graw), N_GENES_EXPECTED))
    ncol = len(graw[0].split("\t"))
    sym = [(ln.split("\t")[1] if ncol >= 2 else ln.split("\t")[0]) for ln in graw]
    sys.stderr.write("   genes file: %d rows, %d column(s); using column %d\n"
                     % (len(graw), ncol, 2 if ncol >= 2 else 1))
    sys.stderr.write("   first 3 symbols: %s\n" % ", ".join(sym[:3]))

    # duplicated symbols, needed both to collapse detection and to keep the
    # feature floor counting SYMBOLS rather than rows
    rows_of = {}
    for i, s in enumerate(sym):
        rows_of.setdefault(s, []).append(i)
    dup_syms = {s: r for s, r in rows_of.items() if len(r) > 1}
    n_features = len(rows_of)
    sys.stderr.write("   %d distinct symbols (%d symbols span >1 row)\n"
                     % (n_features, len(dup_syms)))

    # ---- barcodes --------------------------------------------------------
    bc = read_lines(f_bc)
    if len(bc) != N_BARCODES_EXPECTED:
        die("barcodes file has %d rows, expected %d" % (len(bc), N_BARCODES_EXPECTED))
    ncells = len(bc)

    # Longest-prefix match against the 24 measured prefixes.
    #
    # This match is NOT safe on its own: a prefix that extends an existing one
    # is silently absorbed by it. Verified by tampering -- renaming OP13 to
    # OP99 put all 744 of its cells into OP9, and nothing in the matching
    # logic noticed. What catches it is the PREFIX_CELLS assertion below, which
    # compares against counts measured independently at Gate 0. That assertion
    # is load-bearing. Do not relax it, and do not reorder it after the parse
    # is used.
    prefixes = sorted(PREFIX_CELLS, key=len, reverse=True)
    cell_prefix = [None] * ncells
    for j, b in enumerate(bc):
        for p in prefixes:
            if b.startswith(p):
                cell_prefix[j] = p
                break
    unmatched = [bc[j] for j in range(ncells) if cell_prefix[j] is None]
    if unmatched:
        die("%d barcodes matched no known prefix, e.g. %s" % (len(unmatched), unmatched[:3]))

    got = {}
    for p in cell_prefix:
        got[p] = got.get(p, 0) + 1
    if got != PREFIX_CELLS:
        diffs = []
        for p in sorted(set(got) | set(PREFIX_CELLS)):
            a, b_ = got.get(p, 0), PREFIX_CELLS.get(p, 0)
            if a != b_:
                diffs.append("%s: parsed %d, STAGE0 3.3 says %d" % (p, a, b_))
        die("barcode parse disagrees with the counts measured at Gate 0:\n   "
            + "\n   ".join(diffs))
    sys.stderr.write("   barcode prefixes: 24/24 match the Gate 0 counts exactly\n")

    for p in PREFIX_MAP:
        if p not in PREFIX_CELLS:
            die("PREFIX_MAP has prefix %s absent from the barcode file" % p)
    missing = set(PREFIX_CELLS) - set(PREFIX_MAP)
    if missing:
        die("prefixes present in data but unmapped, extend PREFIX_MAP: %s" % sorted(missing))

    cell_patient = [PREFIX_MAP[p][0] for p in cell_prefix]
    cell_keep    = [PREFIX_MAP[p][1] in INCLUDE_TISSUE for p in cell_prefix]

    patients = sorted({PREFIX_MAP[p][0] for p in PREFIX_CELLS},
                      key=lambda x: int(x[2:]))
    if len(patients) != 16:
        die("recovered %d patients, expected 16: %s" % (len(patients), patients))
    for p in patients:
        if p not in HPV:
            die("patient %s has no HPV label" % p)
    arms = {"HPV+": 0, "HPV-": 0}
    for p in patients:
        arms[HPV[p]] += 1
    if arms != {"HPV+": 11, "HPV-": 5}:
        die("HPV split is %s, expected 11 HPV+ / 5 HPV-" % arms)
    sys.stderr.write("   16 patients, 11 HPV+ / 5 HPV-, as recorded at Gate 0\n")

    # ---- which genes we track -------------------------------------------
    want = set(FCGR) | set(GLYCO)
    for v in MK.values():
        want |= set(v)
    want = {g for g in want if g in rows_of}
    absent = (set(FCGR) | set(GLYCO) | {g for v in MK.values() for g in v}) - want
    if absent:
        sys.stderr.write("   NOTE: not in this annotation, treated as undetected: %s\n"
                         % sorted(absent))
    row_to_gene = {}
    for g in want:
        for i in rows_of[g]:
            row_to_gene[i] = g
    # rows of duplicated symbols, to correct the symbol-level feature count
    dup_row_to_sym = {}
    for s, r in dup_syms.items():
        for i in r:
            dup_row_to_sym[i] = s

    det = {g: bytearray(ncells) for g in want}
    nrow_det = array("i", bytes(4 * ncells))          # rows detected per cell
    # per-cell row counts for duplicated symbols only, to keep the feature
    # floor counting symbols rather than rows
    dup_count = {}                                     # cell -> {sym: nrows}

    # ---- stream the matrix ----------------------------------------------
    sys.stderr.write("   streaming %s (this takes a few minutes)\n" % os.path.basename(f_mtx))
    with gzip.open(f_mtx, "rt", encoding="utf8", errors="replace") as fh:
        header = None
        for ln in fh:
            if ln.startswith("%"):
                continue
            header = ln.split()
            break
        if header is None or len(header) < 3:
            die("could not read the MatrixMarket header")
        nr, nc = int(header[0]), int(header[1])
        if (nr, nc) == (N_GENES_EXPECTED, N_BARCODES_EXPECTED):
            genes_are_rows = True
        elif (nr, nc) == (N_BARCODES_EXPECTED, N_GENES_EXPECTED):
            genes_are_rows = False
        else:
            die("matrix is %dx%d, which matches neither genes x cells (%dx%d) nor its "
                "transpose" % (nr, nc, N_GENES_EXPECTED, N_BARCODES_EXPECTED))
        sys.stderr.write("   matrix %d x %d; genes are %s\n"
                         % (nr, nc, "rows" if genes_are_rows else "columns"))

        # 179M entries in the real file, so the inner loop is kept lean:
        # locals hoisted, one split, and the two dict probes only reached for
        # the rows that matter. Verified to give output identical to the
        # straightforward version on the fixture.
        nnz = 0
        gene_get = row_to_gene.get
        dup_get  = dup_row_to_sym.get
        nd       = nrow_det
        dc       = dup_count
        for ln in fh:
            a, b_, v = ln.split()
            if v == "0":
                continue
            if genes_are_rows:
                gi = int(a) - 1; cj = int(b_) - 1
            else:
                gi = int(b_) - 1; cj = int(a) - 1
            nd[cj] += 1
            nnz += 1
            g = gene_get(gi)
            if g is not None:
                det[g][cj] = 1
            s = dup_get(gi)
            if s is not None:
                dd = dc.get(cj)
                if dd is None:
                    dd = {}; dc[cj] = dd
                dd[s] = dd.get(s, 0) + 1
    sys.stderr.write("   %d non-zero entries read\n" % nnz)

    # symbol-level feature count = rows detected minus double-counted duplicates
    ngene = array("i", nrow_det)
    for cj, dd in dup_count.items():
        ngene[cj] -= sum(n - 1 for n in dd.values())

    # ---- classify --------------------------------------------------------
    def d_all(gs, j):
        gs = [g for g in gs if g in det]
        return bool(gs) and all(det[g][j] for g in gs)

    def d_any(gs, j):
        gs = [g for g in gs if g in det]
        return any(det[g][j] for g in gs)

    def d_none(gs, j):
        gs = [g for g in gs if g in det]
        return not any(det[g][j] for g in gs)

    per_pat = {p: {"cells": 0, "ngene": [], "types": {t: [] for t in TYPES}}
               for p in patients}
    for j in range(ncells):
        if not cell_keep[j] or ngene[j] < min_genes:
            continue
        p = cell_patient[j]
        rec = per_pat[p]
        rec["cells"] += 1
        rec["ngene"].append(ngene[j])
        if d_all(MK["asc_pos"], j) and d_any(MK["asc_any"], j) and d_none(MK["asc_neg"], j):
            rec["types"]["ASC"].append(j)
        if d_all(MK["b_pos"], j) and d_none(MK["b_neg"], j):
            rec["types"]["B"].append(j)
        if d_all(MK["mono_pos"], j) and d_any(MK["mono_any"], j):
            rec["types"]["MONO_MAC"].append(j)
        if d_all(MK["nk_pos"], j) and d_none(MK["nk_neg"], j):
            rec["types"]["NK"].append(j)

    # ---- write -----------------------------------------------------------
    cols = ["sample", "patient", "hpv_status", "n_barcodes_file", "n_cells_pass",
            "median_genes", "min_genes_used", "n_features"]
    cols += ["n_%s" % t for t in TYPES]
    for g in FCGR + GLYCO:
        for t in TYPES:
            cols.append("det_%s_in_%s" % (g, t))

    os.makedirs(os.path.dirname(os.path.abspath(out_tsv)) or ".", exist_ok=True)
    with open(out_tsv, "w", newline="", encoding="utf8") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(cols)
        for p in patients:
            rec = per_pat[p]
            n_in = sum(PREFIX_CELLS[pf] for pf in PREFIX_CELLS
                       if PREFIX_MAP[pf][0] == p and PREFIX_MAP[pf][1] in INCLUDE_TISSUE)
            r = {
                "sample": p, "patient": p, "hpv_status": HPV[p],
                "n_barcodes_file": n_in, "n_cells_pass": rec["cells"],
                "median_genes": (statistics.median(rec["ngene"]) if rec["ngene"] else ""),
                "min_genes_used": min_genes, "n_features": n_features,
            }
            for t in TYPES:
                r["n_%s" % t] = len(rec["types"][t])
            for g in FCGR + GLYCO:
                for t in TYPES:
                    idx = rec["types"][t]
                    key = "det_%s_in_%s" % (g, t)
                    if g not in det or not idx:
                        r[key] = "NA"
                    else:
                        r[key] = "%.6f" % (sum(det[g][j] for j in idx) / len(idx))
            w.writerow([r[c] for c in cols])

    print("\n== wrote %s : %d patients" % (out_tsv, len(patients)))
    print("== tumour-only, fractions summed per patient; adjacent_normal and lymph_node excluded")
    print("== OP35's tumour is the OP35BOT prefix (base of tongue), see CHANGELOG D-4\n")
    print("%-6s %-5s %8s %8s %6s %6s %9s %5s"
          % ("pat", "hpv", "barcodes", "pass", "ASC", "B", "MONO_MAC", "NK"))
    for p in patients:
        rec = per_pat[p]
        n_in = sum(PREFIX_CELLS[pf] for pf in PREFIX_CELLS
                   if PREFIX_MAP[pf][0] == p and PREFIX_MAP[pf][1] in INCLUDE_TISSUE)
        print("%-6s %-5s %8d %8d %6d %6d %9d %5d"
              % (p, HPV[p], n_in, rec["cells"], len(rec["types"]["ASC"]),
                 len(rec["types"]["B"]), len(rec["types"]["MONO_MAC"]),
                 len(rec["types"]["NK"])))
    print("\n== thresholds in STAGE0.md section 0 are not to be moved after seeing this.")
    print("== next: python -I scripts/evaluate_gate1.py <this tsv> --cohort gse182227")



if __name__ == "__main__":
    main()
