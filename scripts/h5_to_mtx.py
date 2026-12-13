#!/usr/bin/env python3
"""Convert 10x .h5 matrices to the MatrixMarket triplets the audited R pipeline reads.

Per STAGE5_REPLICATION_PREREG.md section 6 and CHANGELOG.md D-11: convert the DATA, never
edit the script that produced the frozen counts. Output names follow the GSE139324
convention so paired_pseudobulk.R needs no new format code.

Also writes a manifest with per-sample barcode counts and the sha256 of each input, and
ASSERTS that every gene the frozen pipeline needs is present.

Usage:
  python -I h5_to_mtx.py <in_dir_of_h5> <out_dir> <map_tsv>

<map_tsv>: tab-separated, no header, one line per sample to convert:
    <h5 filename>  <GSM>  <patient_number>  <PBMC|TIL>
Samples absent from the map are skipped, so the granulocyte (high-density) fraction and the
healthy donors are excluded by simply leaving them out.
"""
import sys, os, gzip, hashlib, csv

REQUIRED = ["FCGR1A", "FCGR2A", "FCGR2B", "FCGR3A", "FCGR3B",
            "LYZ", "CD68", "CD14", "MS4A1", "CD79A", "MZB1", "XBP1", "JCHAIN",
            "PRDM1", "SDC1", "CD19", "NKG7", "GNLY", "KLRD1", "CD3E"]


def sha256(p):
    h = hashlib.sha256()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def main():
    import h5py
    in_dir, out_dir, map_tsv = sys.argv[1], sys.argv[2], sys.argv[3]
    os.makedirs(out_dir, exist_ok=True)
    rows = [r for r in csv.reader(open(map_tsv, encoding="utf8"), delimiter="\t")
            if r and not r[0].startswith("#")]
    if not rows:
        sys.exit("FAIL: map file has no entries")
    man = []
    for fn, gsm, pid, comp in rows:
        src = os.path.join(in_dir, fn)
        if not os.path.exists(src):
            sys.exit("FAIL: missing input %s" % src)
        if comp not in ("PBMC", "TIL"):
            sys.exit("FAIL: compartment must be PBMC or TIL, got %r" % comp)
        f = h5py.File(src, "r")
        top = list(f)
        if len(top) != 1:
            sys.exit("FAIL: %s has %d top-level groups, expected 1" % (fn, len(top)))
        g = f[top[0]]
        names = [x.decode() for x in g["features"]["name"][:]]
        ftypes = set(x.decode() for x in g["features"]["feature_type"][:])
        if ftypes != {"Gene Expression"}:
            sys.exit("FAIL: %s has non-expression features: %s" % (fn, sorted(ftypes)))
        missing = [x for x in REQUIRED if x not in set(names)]
        if missing:
            sys.exit("FAIL: %s is missing required genes: %s" % (fn, ",".join(missing)))
        ng, nc = (int(x) for x in g["shape"][:])
        if ng != len(names):
            sys.exit("FAIL: %s shape says %d genes, features say %d" % (fn, ng, len(names)))
        data, indices, indptr = g["data"][:], g["indices"][:], g["indptr"][:]
        if len(indptr) != nc + 1:
            sys.exit("FAIL: %s indptr length %d, expected %d" % (fn, len(indptr), nc + 1))
        bcs = [x.decode() for x in g["barcodes"][:]]

        stem = "%s_HNSCC_%s_%s" % (gsm, pid, comp)
        # CSC: column j holds cell j, indices are gene rows. MatrixMarket is 1-based.
        with gzip.open(os.path.join(out_dir, stem + "_matrix.mtx.gz"), "wt") as o:
            o.write("%%MatrixMarket matrix coordinate integer general\n")
            o.write("%d %d %d\n" % (ng, nc, len(data)))
            for j in range(nc):
                for k in range(indptr[j], indptr[j + 1]):
                    o.write("%d %d %d\n" % (int(indices[k]) + 1, j + 1, int(data[k])))
        with gzip.open(os.path.join(out_dir, stem + "_genes.tsv.gz"), "wt") as o:
            ids = [x.decode() for x in g["features"]["id"][:]]
            for i, s in zip(ids, names):
                o.write("%s\t%s\n" % (i, s))
        with gzip.open(os.path.join(out_dir, stem + "_barcodes.tsv.gz"), "wt") as o:
            for b in bcs:
                o.write("%s\n" % b)
        man.append((stem, fn, ng, nc, len(data), sha256(src)))
        print("  %-34s %6d genes x %6d cells, %10d nnz" % (stem, ng, nc, len(data)))

    with open(os.path.join(out_dir, "CONVERSION_MANIFEST.tsv"), "w",
              encoding="utf8", newline="") as o:
        w = csv.writer(o, delimiter="\t")
        w.writerow(["stem", "source_h5", "n_genes", "n_barcodes", "nnz", "sha256_of_source"])
        for r in man:
            w.writerow(r)
    print("\nconverted %d samples; manifest + source sha256 in %s/CONVERSION_MANIFEST.tsv"
          % (len(man), out_dir))
    print("NOTE: these .h5 files are NOT cell-called (exactly 10,000 barcodes each).")
    print("      The 200-gene floor in the R pipeline does the cell calling.")


if __name__ == "__main__":
    main()
