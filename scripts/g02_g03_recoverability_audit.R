#!/usr/bin/env Rscript
# Stage 1 — Gate 0 criteria G0.2 (ASC recoverability) and G0.3 (FcgR detectability)
#
# Produces counts only. No biology, no differential testing, no figures.
# Dependencies: Matrix. Deliberately not Seurat — this is a counting audit whose
# result decides whether the Stage 2 clustering is worth building.
#
# IMPORTANT SCOPE LIMIT, verified 2026-12-10:
# GEO distributes Cell Ranger *filtered* matrices for GSE139324, not raw droplet
# matrices. Barcodes already passed Cell Ranger cell-calling. Cells discarded at
# that step cannot be recovered without reprocessing FASTQs from SRA, which is
# out of scope. This matters less for antibody-secreting cells than it would for
# a low-RNA population: ASCs are RNA-rich and are preferentially *retained* by
# cell-calling. The risk being measured here is biological scarcity plus the
# CD45+ sort, not QC deletion. Report it that way.
#
# Usage:
#   Rscript g02_g03_recoverability_audit.R <gsm_dir> <out_tsv> [min_genes]
#
#   <gsm_dir>  directory holding *_barcodes.tsv.gz, *_genes.tsv.gz, *_matrix.mtx.gz
#              triplets, one set per GSM, as extracted from GSE139324_RAW.tar
#   <out_tsv>  output path
#   [min_genes] permissive per-cell feature floor. Default 200. Set deliberately
#              low; a stricter threshold is a Stage 2 decision, not this one's.

suppressPackageStartupMessages(library(Matrix))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 2L) {
  stop("usage: Rscript g02_g03_recoverability_audit.R <gsm_dir> <out_tsv> [min_genes]")
}
gsm_dir   <- args[[1]]
out_tsv   <- args[[2]]
min_genes <- if (length(args) >= 3L) as.integer(args[[3]]) else 200L

if (!dir.exists(gsm_dir)) stop("gsm_dir does not exist: ", gsm_dir)

# ---- marker definitions, fixed in STAGE0.md section 3.2 -------------------
# Exact symbol match only. The feature space contains B4GALT1-AS1, FUT8-AS1 and
# MGAT3-AS1; any substring or regex match silently captures antisense
# transcripts (STAGE0.md fact 17).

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

# FcgR outcome genes. FCGR3A is BOTH a non-classical monocyte marker and an
# outcome here, so it is never used to define a cell type it is measured in.
FCGR <- c("FCGR1A", "FCGR2A", "FCGR2B", "FCGR3A", "FCGR3B")

# Glycosylation genes, for the restricted FUT8 sub-analysis. Carried as counts
# only; interpretation constrained by STAGE0.md section 2.1 / R0.3.
GLYCO <- c("FUT8", "B4GALT1", "ST6GAL1", "MGAT1", "MGAT2", "MGAT3",
           "MAN2A1", "MAN2A2")

# ---- sample discovery ----------------------------------------------------

mtx_files <- list.files(gsm_dir, pattern = "_matrix\\.mtx(\\.gz)?$", full.names = TRUE)
if (!length(mtx_files)) stop("no *_matrix.mtx(.gz) files found in ", gsm_dir)

stem_of <- function(p) sub("_matrix\\.mtx(\\.gz)?$", "", p)

sibling <- function(stem, what) {
  cand <- c(paste0(stem, "_", what, ".tsv.gz"), paste0(stem, "_", what, ".tsv"))
  hit <- cand[file.exists(cand)]
  if (!length(hit)) stop("missing ", what, " file for stem: ", basename(stem))
  hit[[1]]
}

sample_name <- function(stem) {
  # GSM4138111_HNSCC_1_TIL -> HNSCC_1_TIL
  sub("^GSM[0-9]+_", "", basename(stem))
}

# ---- per-sample audit ----------------------------------------------------

audit_one <- function(mtx_path) {
  stem <- stem_of(mtx_path)
  sname <- sample_name(stem)
  message("[", sname, "] reading")

  genes <- read.delim(sibling(stem, "genes"), header = FALSE,
                      stringsAsFactors = FALSE, colClasses = "character")
  # GSE139324 genes.tsv is two-column: ENSG id, symbol. Symbols in column 2.
  sym <- if (ncol(genes) >= 2L) genes[[2]] else genes[[1]]

  bc <- readLines(sibling(stem, "barcodes"))

  m <- readMM(mtx_path)
  if (nrow(m) != length(sym) || ncol(m) != length(bc)) {
    stop("[", sname, "] dimension mismatch: matrix ", nrow(m), "x", ncol(m),
         " vs genes ", length(sym), " barcodes ", length(bc))
  }
  m <- as(m, "CsparseMatrix")

  # Collapse duplicated symbols by summing. Duplicates are present in this
  # annotation; taking the first row silently discards counts.
  if (anyDuplicated(sym)) {
    keep_order <- unique(sym)
    grp <- factor(sym, levels = keep_order)
    agg <- Matrix::fac2sparse(grp) %*% m
    m <- agg
    sym <- keep_order
  }
  rownames(m) <- sym

  # Permissive feature floor only. No mito filter, no upper bound: this audit
  # must not remove the cells it is counting.
  genes_per_cell <- Matrix::colSums(m > 0)
  pass <- genes_per_cell >= min_genes
  mf <- m[, pass, drop = FALSE]

  present <- function(g) g[g %in% rownames(mf)]
  det <- function(gs) {
    gs <- present(gs)
    if (!length(gs)) return(rep(FALSE, ncol(mf)))
    if (length(gs) == 1L) return(as.vector(mf[gs, ] > 0))
    Matrix::colSums(mf[gs, , drop = FALSE] > 0) == length(gs)
  }
  det_any <- function(gs) {
    gs <- present(gs)
    if (!length(gs)) return(rep(FALSE, ncol(mf)))
    Matrix::colSums(mf[gs, , drop = FALSE] > 0) > 0
  }
  det_none <- function(gs) {
    gs <- present(gs)
    if (!length(gs)) return(rep(TRUE, ncol(mf)))
    Matrix::colSums(mf[gs, , drop = FALSE] > 0) == 0
  }

  is_asc  <- det(MK$asc_pos) & det_any(MK$asc_any) & det_none(MK$asc_neg)
  is_b    <- det(MK$b_pos) & det_none(MK$b_neg)
  is_mono <- det(MK$mono_pos) & det_any(MK$mono_any)
  is_nk   <- det(MK$nk_pos) & det_none(MK$nk_neg)

  types <- list(ASC = is_asc, B = is_b, MONO_MAC = is_mono, NK = is_nk)

  row <- data.frame(
    sample          = sname,
    gsm             = sub("_.*$", "", basename(stem)),
    n_barcodes_file = length(bc),
    n_cells_pass    = sum(pass),
    median_genes    = as.numeric(stats::median(genes_per_cell)),
    min_genes_used  = min_genes,
    n_features      = nrow(mf),
    stringsAsFactors = FALSE
  )

  for (tn in names(types)) row[[paste0("n_", tn)]] <- sum(types[[tn]])

  # G0.3 — detection rate of each FcgR gene within each cell type
  for (g in c(FCGR, GLYCO)) {
    gp <- present(g)
    for (tn in names(types)) {
      col <- paste0("det_", g, "_in_", tn)
      n_t <- sum(types[[tn]])
      if (!length(gp) || n_t == 0L) {
        row[[col]] <- NA_real_
      } else {
        row[[col]] <- sum(mf[g, types[[tn]]] > 0) / n_t
      }
    }
  }

  row
}

res <- do.call(rbind, lapply(mtx_files, audit_one))
res <- res[order(res$sample), , drop = FALSE]

dir.create(dirname(out_tsv), recursive = TRUE, showWarnings = FALSE)
write.table(res, out_tsv, sep = "\t", quote = FALSE, row.names = FALSE)

cat("\n== wrote ", out_tsv, " : ", nrow(res), " samples\n", sep = "")
cat("== cell-type counts\n")
print(res[, c("sample", "n_cells_pass", "n_ASC", "n_B", "n_MONO_MAC", "n_NK")],
      row.names = FALSE)
cat("\n== reminder: thresholds in STAGE0.md section 0 are not to be moved after",
    "seeing this output.\n")
