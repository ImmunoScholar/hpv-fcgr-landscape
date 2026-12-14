#!/usr/bin/env Rscript
# Stage 9c: strata defined ONCE on a COMMON REFERENCE pooled across all 52 samples,
# then paired patient-level pseudobulk within each shared state.
#
# Stage 9b z-scored marker scores WITHIN each sample, so "macrophage-like" in blood was
# not defined on the same scale as "macrophage-like" in tumour. This script pools every
# cell from every sample, computes one mean and sd per marker score across that pool, and
# assigns strata against those common statistics. Cell states are therefore jointly
# defined and directly comparable between compartments.
#
# Classification markers and the frozen MONO_MAC rule are unchanged.
# Usage: Rscript fcgr2b_shared_states.R <gsm_dir> <out_tsv> [min_genes] [min_cells] [min_stratum]

suppressPackageStartupMessages(library(Matrix))
a <- commandArgs(trailingOnly = TRUE)
if (length(a) < 2L) stop("usage: <gsm_dir> <out_tsv> [min_genes] [min_cells] [min_stratum]")
gsm_dir <- a[1]; out_tsv <- a[2]
min_genes <- if (length(a) >= 3L) as.integer(a[3]) else 200L
min_cells <- if (length(a) >= 4L) as.integer(a[4]) else 100L
min_strat <- if (length(a) >= 5L) as.integer(a[5]) else 30L

MK <- list(mono_pos = c("LYZ"), mono_any = c("CD68", "CD14"))
GENE <- "FCGR2B"
MAC_LIKE  <- c("C1QA", "C1QB", "APOE", "TREM2", "MRC1")
MONO_LIKE <- c("FCN1", "S100A8", "S100A9", "SELL", "VCAN")

f <- list.files(gsm_dir, pattern = "_matrix\\.mtx(\\.gz)?$", full.names = TRUE)
f <- f[grep("HNSCC_[0-9]+_(PBMC|TIL)", basename(f))]
if (length(f) != 52L) stop("expected 52 samples, found ", length(f))
cat("== ", length(f), " samples\n", sep = "")

sib <- function(stem, w) {
  h <- list.files(dirname(stem), pattern = paste0("^", basename(stem), "_", w, "\\.tsv(\\.gz)?$"),
                  full.names = TRUE)
  if (!length(h)) stop("missing ", w, " for ", basename(stem)); h[1]
}

# ---- pass 1: per-cell FCGR2B counts, library sizes and raw marker scores ----
P <- list()
for (mf0 in f) {
  stem <- sub("_matrix\\.mtx(\\.gz)?$", "", mf0)
  sn <- sub("^GSM[0-9]+_", "", basename(stem))
  m <- as(Matrix::readMM(mf0), "CsparseMatrix")
  gen <- read.delim(sib(stem, "genes"), header = FALSE, stringsAsFactors = FALSE)
  sym <- if (ncol(gen) >= 2L) gen[[2]] else gen[[1]]
  if (nrow(m) != length(sym)) stop("[", sn, "] dim mismatch")
  if (anyDuplicated(sym)) {
    ko <- unique(sym); m <- Matrix::fac2sparse(factor(sym, levels = ko)) %*% m; sym <- ko
  }
  rownames(m) <- sym
  mf <- m[, Matrix::colSums(m > 0) >= min_genes, drop = FALSE]
  pr <- function(g) g[g %in% rownames(mf)]
  det <- function(g) { g <- pr(g); if (!length(g)) rep(FALSE, ncol(mf)) else
    if (length(g) == 1L) as.vector(mf[g, ] > 0) else Matrix::colSums(mf[g, , drop = FALSE] > 0) == length(g) }
  dany <- function(g) { g <- pr(g); if (!length(g)) rep(FALSE, ncol(mf)) else Matrix::colSums(mf[g, , drop = FALSE] > 0) > 0 }
  sub <- mf[, det(MK$mono_pos) & dany(MK$mono_any), drop = FALSE]
  if (!ncol(sub) || !(GENE %in% rownames(sub))) { cat("   ", sn, ": skipped\n", sep = ""); next }
  libs <- Matrix::colSums(sub)
  sc <- function(gs) { gs <- gs[gs %in% rownames(sub)]
    if (!length(gs)) return(rep(0, ncol(sub)))
    l <- libs; l[l == 0] <- NA
    v <- colMeans(as.matrix(log1p(t(t(sub[gs, , drop = FALSE]) / l) * 1e4)), na.rm = TRUE)
    v[is.na(v)] <- 0; v }
  P[[sn]] <- list(patient = sub("_(PBMC|TIL)$", "", sn),
                  comp = if (grepl("_PBMC$", sn)) "BLOOD" else "TUMOUR",
                  cnt = as.numeric(sub[GENE, ]), libs = as.numeric(libs),
                  mac = sc(MAC_LIKE), mono = sc(MONO_LIKE))
  cat("   ", sn, ": ", ncol(sub), " myeloid\n", sep = "")
}

# ---- common reference: pooled mean and sd across EVERY cell in EVERY sample ----
allmac <- unlist(lapply(P, `[[`, "mac")); allmono <- unlist(lapply(P, `[[`, "mono"))
ref <- c(mac_mean = mean(allmac), mac_sd = stats::sd(allmac),
         mono_mean = mean(allmono), mono_sd = stats::sd(allmono))
cat("\n== common reference over ", length(allmac), " pooled myeloid cells\n", sep = "")
print(round(ref, 4))

# ---- pass 2: assign against the common reference, then pseudobulk ----
rows <- list()
for (sn in names(P)) {
  x <- P[[sn]]
  zm <- (x$mac - ref["mac_mean"]) / ref["mac_sd"]
  zo <- (x$mono - ref["mono_mean"]) / ref["mono_sd"]
  st <- ifelse(zm > zo, "mac_like", "mono_like")
  r <- data.frame(patient = x$patient, sample = sn, compartment = x$comp,
                  n_myeloid = length(x$cnt), stringsAsFactors = FALSE)
  for (s in c("mono_like", "mac_like")) {
    i <- which(st == s); tot <- sum(x$libs[i])
    r[[paste0("n_", s)]] <- length(i)
    r[[paste0("log2cpm1_", s)]] <- if (length(i) && tot > 0)
      log2(sum(x$cnt[i]) / tot * 1e6 + 1) else NA_real_
  }
  r$n_unassigned <- 0L
  rows[[sn]] <- r
}
res <- do.call(rbind, rows)
dir.create(dirname(out_tsv), recursive = TRUE, showWarnings = FALSE)
write.table(res, out_tsv, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")
cat("\n== wrote ", out_tsv, " : ", nrow(res), " rows\n", sep = "")
for (s in c("mono_like", "mac_like"))
  cat("   ", s, ": median cells ", stats::median(res[[paste0("n_", s)]]), "\n", sep = "")
cat("\n== NO TEST WAS RUN. Next: scripts/strata_test.py on this file.\n")
