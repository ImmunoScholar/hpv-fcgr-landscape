#!/usr/bin/env Rscript
# Stage 2, blood arm: per-patient pseudobulk from the GSE139324 PBMC samples.
#
# Governed by STAGE2_BLOOD_PREREG.md, frozen 2026-12-11. This script COMPUTES NO TEST
# and prints no group comparison, so its output can be inspected without seeing a p-value.
# The test lives in scripts/blood_test.py.
#
# Cell classification is byte-identical in logic to scripts/g02_g03_recoverability_audit.R
# (STAGE0.md section 3.2). Do not "improve" the markers here: the Stage 1 counts that
# justified this arm were produced by these rules, and changing them invalidates the gate.
#
# Usage:
#   Rscript blood_pseudobulk.R <gsm_dir> <out_tsv> [min_genes] [min_cells]
#     gsm_dir    directory of flat per-GSM triplets (the stage1_fetch.sh layout)
#     min_genes  permissive feature floor, default 200
#     min_cells  per-patient inclusion rule for a cell type, default 100 (the G0.3 figure)

suppressPackageStartupMessages(library(Matrix))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("usage: Rscript blood_pseudobulk.R <gsm_dir> <out_tsv> [min_genes] [min_cells]")
}
gsm_dir   <- args[1]
out_tsv   <- args[2]
min_genes <- if (length(args) >= 3L) as.integer(args[3]) else 200L
min_cells <- if (length(args) >= 4L) as.integer(args[4]) else 100L
if (!dir.exists(gsm_dir)) stop("gsm_dir does not exist: ", gsm_dir)

# ---- frozen definitions, identical to the Stage 1 audit ---------------------
MK <- list(
  asc_pos   = c("MZB1", "XBP1", "JCHAIN"),
  asc_any   = c("PRDM1", "SDC1"),
  asc_neg   = c("MS4A1", "CD19"),
  b_pos     = c("MS4A1", "CD79A"),
  b_neg     = c("MZB1"),
  mono_pos  = c("LYZ"),
  mono_any  = c("CD68", "CD14"),
  nk_pos    = c("NKG7", "GNLY", "KLRD1"),
  nk_neg    = c("CD3E")
)
# Genes carried forward. FCGR3B is excluded by STAGE0 fact #24 and measured at
# 0.009 in blood monocytes; it is kept here ONLY so the output records that it is
# near zero, and STAGE2_BLOOD_PREREG.md section 4 forbids testing it.
GENES <- c("FCGR1A", "FCGR2A", "FCGR2B", "FCGR3A", "FCGR3B",
           "FUT8", "B4GALT1", "ST6GAL1", "MGAT1", "MGAT2", "MGAT3",
           "MAN2A1", "MAN2A2")
TYPES <- c("MONO_MAC", "NK", "B", "ASC")

# ---- discover PBMC samples only -------------------------------------------
mtx_files <- list.files(gsm_dir, pattern = "_matrix\\.mtx(\\.gz)?$", full.names = TRUE)
if (!length(mtx_files)) stop("no *_matrix.mtx(.gz) files found in ", gsm_dir)
# PBMC samples of HNSCC patients. Healthy donors (HD_*) are a reference, not an
# arm, and are excluded here per prereg section 2.
pbmc <- grep("HNSCC_[0-9]+_PBMC", basename(mtx_files), value = FALSE)
mtx_files <- mtx_files[pbmc]
if (!length(mtx_files)) {
  stop("no HNSCC_*_PBMC matrices found in ", gsm_dir,
       " -- this script is for the blood arm only")
}
if (length(mtx_files) != 26L) {
  stop("expected 26 HNSCC PBMC samples (STAGE0.md fact: 26 patients), found ",
       length(mtx_files), ". Refusing to run on an incomplete cohort.")
}
cat("== ", length(mtx_files), " PBMC samples\n", sep = "")

sibling <- function(stem, what) {
  hit <- list.files(dirname(stem),
                    pattern = paste0("^", basename(stem), "_", what, "\\.tsv(\\.gz)?$"),
                    full.names = TRUE)
  if (!length(hit)) stop("missing ", what, " file for stem: ", basename(stem))
  hit[1]
}

one_sample <- function(f) {
  stem  <- sub("_matrix\\.mtx(\\.gz)?$", "", f)
  sname <- sub("^GSM[0-9]+_", "", basename(stem))
  patient <- sub("_PBMC$", "", sname)

  m   <- Matrix::readMM(f)
  gen <- read.delim(sibling(stem, "genes"), header = FALSE, stringsAsFactors = FALSE)
  bc  <- readLines(sibling(stem, "barcodes"))
  sym <- if (ncol(gen) >= 2L) gen[[2]] else gen[[1]]

  if (nrow(m) != length(sym) || ncol(m) != length(bc)) {
    stop("[", sname, "] dimension mismatch: matrix ", nrow(m), "x", ncol(m),
         " vs genes ", length(sym), " barcodes ", length(bc))
  }
  m <- as(m, "CsparseMatrix")
  if (anyDuplicated(sym)) {
    keep_order <- unique(sym)
    grp <- factor(sym, levels = keep_order)
    m <- Matrix::fac2sparse(grp) %*% m
    sym <- keep_order
  }
  rownames(m) <- sym

  genes_per_cell <- Matrix::colSums(m > 0)
  mf <- m[, genes_per_cell >= min_genes, drop = FALSE]

  present <- function(g) g[g %in% rownames(mf)]
  det <- function(gs) {
    gs <- present(gs); if (!length(gs)) return(rep(FALSE, ncol(mf)))
    if (length(gs) == 1L) return(as.vector(mf[gs, ] > 0))
    Matrix::colSums(mf[gs, , drop = FALSE] > 0) == length(gs)
  }
  det_any <- function(gs) {
    gs <- present(gs); if (!length(gs)) return(rep(FALSE, ncol(mf)))
    Matrix::colSums(mf[gs, , drop = FALSE] > 0) > 0
  }
  det_none <- function(gs) {
    gs <- present(gs); if (!length(gs)) return(rep(TRUE, ncol(mf)))
    Matrix::colSums(mf[gs, , drop = FALSE] > 0) == 0
  }

  cls <- list(
    ASC      = det(MK$asc_pos) & det_any(MK$asc_any) & det_none(MK$asc_neg),
    B        = det(MK$b_pos) & det_none(MK$b_neg),
    MONO_MAC = det(MK$mono_pos) & det_any(MK$mono_any),
    NK       = det(MK$nk_pos) & det_none(MK$nk_neg)
  )

  out <- list()
  for (tn in TYPES) {
    sel <- cls[[tn]]
    n_t <- sum(sel)
    # Sum raw counts across the patient's cells of this type, then normalise ONCE.
    # prereg section 3: summing beats averaging per-cell normalised values, which
    # would weight low-depth cells equally with high-depth ones.
    if (n_t > 0L) {
      sub <- mf[, sel, drop = FALSE]
      gsum <- Matrix::rowSums(sub)
      libsize <- sum(gsum)
    } else {
      gsum <- setNames(rep(0, nrow(mf)), rownames(mf))
      libsize <- 0
    }
    for (g in GENES) {
      if (!(g %in% rownames(mf))) {
        cnt <- NA_real_; cpm <- NA_real_; frac <- NA_real_
      } else {
        cnt <- as.numeric(gsum[[g]])
        cpm <- if (libsize > 0) cnt / libsize * 1e6 else NA_real_
        frac <- if (n_t > 0L) sum(mf[g, sel] > 0) / n_t else NA_real_
      }
      out[[length(out) + 1L]] <- data.frame(
        patient      = patient,
        sample       = sname,
        cell_type    = tn,
        gene         = g,
        n_cells      = n_t,
        passes_min   = n_t >= min_cells,
        libsize      = libsize,
        count        = cnt,
        cpm          = cpm,
        log2cpm1     = if (is.na(cpm)) NA_real_ else log2(cpm + 1),
        frac_detected = frac,
        median_genes = as.numeric(stats::median(genes_per_cell)),
        min_genes_used = min_genes,
        stringsAsFactors = FALSE
      )
    }
  }
  cat("   ", sname, ": ", ncol(mf), " cells pass; ",
      paste(sprintf("%s=%d", TYPES, vapply(TYPES, function(x) sum(cls[[x]]), 0L)),
            collapse = " "), "\n", sep = "")
  do.call(rbind, out)
}

res <- do.call(rbind, lapply(mtx_files, one_sample))
res <- res[order(res$cell_type, res$gene, res$patient), , drop = FALSE]

if (length(unique(res$patient)) != 26L) {
  stop("recovered ", length(unique(res$patient)), " patients, expected 26")
}

dir.create(dirname(out_tsv), recursive = TRUE, showWarnings = FALSE)
write.table(res, out_tsv, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

cat("\n== wrote ", out_tsv, " : ", nrow(res), " rows, ",
    length(unique(res$patient)), " patients\n", sep = "")
cat("== patients meeting the ", min_cells, "-cell rule, per cell type:\n", sep = "")
for (tn in TYPES) {
  sub <- res[res$cell_type == tn & res$gene == GENES[1], ]
  cat("   ", sprintf("%-9s %2d of %d", tn, sum(sub$passes_min), nrow(sub)), "\n", sep = "")
}
cat("\n== NO TEST WAS RUN. Next: scripts/blood_test.py, per STAGE2_BLOOD_PREREG.md.\n")
cat("== Thresholds in that document are frozen and must not be changed after this output.\n")
