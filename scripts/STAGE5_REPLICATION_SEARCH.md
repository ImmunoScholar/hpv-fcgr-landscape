# Replication target search for the `FCGR2B` compartment shift

**Written 2026-12-12. Verdict on the leading candidate: `MARGINAL — probably not evaluable`,
for a measurable reason. Recommendation in §6.**

Objective: an independent cohort with **paired blood and tumour from the same patients** in which
to test the Stage 3 finding (`FCGR2B` 9.18-fold higher in tumour myeloid cells, 21/21 patients).

---

## 1. How small a replication can be

Exact Wilcoxon signed-rank, two-sided, α = 0.05:

| pairs | smallest attainable p | power at dz = 1.0 | at dz = 2.0 | at dz = 3.48 (observed) |
|---|---|---|---|---|
| 5 | **0.0625** | — | — | — |
| 6 | 0.031 | 0.36 | 0.87 | **1.00** |
| 8 | 0.0078 | 0.61 | 0.99 | 1.00 |
| 12 | 0.00049 | 0.85 | 1.00 | 1.00 |

**At 5 pairs significance is unreachable** — the smallest possible p exceeds 0.05. **Six evaluable
pairs is a hard floor** and must be a pre-registered stopping condition.

So patient count is not the binding constraint. The constraints are: matched blood *and* tumour
from the same patients; ≥ 100 recoverable myeloid cells in **both** compartments; and `FCGR2B`
detectable at all, since it sat at 0.041 in GSE139324 blood.

## 2. Search performed

GEO DataSets, four E-utilities queries: myeloid-focused series with blood; explicit
matched/paired blood-and-tumour scRNA-seq; single-cell with PBMC and tumour; and HNSCC with
blood. Hits 61, 32, 348 and 48 respectively; the top candidates were ranked by whether title and
summary mentioned myeloid cells, blood, tumour and pairing, then inspected individually.

Rejected on inspection: `GSE297652` (prostate — tumour from five patients and PBMC from a
*different* cohort, so not paired), `GSE320155` and `GSE322527` (CD4 T cells only),
`GSE305118` (AML blood and marrow, not tumour), `GSE154763` (pan-cancer myeloid atlas — raw data
is in the Genome Sequence Archive under `PRJCA001702` with "disclosure permissions currently
being requested", so not retrievable).

## 3. Leading candidate: GSE309368

*Science Immunology*, **PMID 41385607**, public 26 Sep 2025, NIH (NCT03429036), contributors
including Clint T. Allen.

**Design fits unusually well:**

- **8 oral cavity SCC patients with paired fresh blood and tumour**, plus 5 healthy donors.
- **Treatment-naive** — newly diagnosed, sampled at standard-of-care surgery.
- Blood in low-density (PBMC-equivalent) and high-density (granulocyte) fractions. **Use
  low-density only**, matching GSE139324's PBMC.
- Tumour is **CD45+**, matching GSE139324's TIL sort exactly.
- **~230 MB** for the 16 samples needed — a quarter of GSE226620.
- **Oral cavity SCC is predominantly HPV−.** Stage 3 could not test HPV-independence with 4 HPV+
  pairs; a clean replication in an HPV− cohort shows the shift is not HPV-driven without needing
  an HPV contrast.

**Format verified by opening a file:** 36,601 features, **all `Gene Expression`** (no antibody
rows), GRCh38, CSC genes × cells. **All 20 genes this project needs are present, `FCGR2B`
included.** 10 duplicated symbols, which the frozen scripts already collapse.

**Useful asymmetry:** blood is CD11b+ sorted while tumour is CD45+, where GSE139324 was CD45+ on
both sides. That is a confound — but a *different* one. A shift that survives a different sorting
asymmetry is better evidence than one replicated under an identical design.

## 4. Two measured problems

### 4.1 The matrices are not cell-called, despite their filenames

Every file is named `filtered_feature_bc_matrix.h5`. **Every one of the five inspected has exactly
10,000 barcodes** — a fixed cap, not a cell-calling outcome — and depth varies about
**4,000-fold** across samples:

| sample | barcodes | median genes/cell | cells ≥ 200 genes |
|---|---|---|---|
| OCSCC5 tumour | 10,000 | **4** | 387 |
| OCSCC6 tumour | 10,000 | **1** | 578 |
| OCSCC6 blood LD | 10,000 | 7 | 3,849 |
| OCSCC7 tumour | 10,000 | 334 | 5,678 |
| OCSCC7 blood LD | 10,000 | **3,904** | 9,992 |

So the 200-gene floor does the cell calling, and usable cells run from 387 to 9,992.

### 4.2 The frozen classifier measures depth here, not myeloid content

Applying the frozen rule verbatim — `MONO_MAC = LYZ+ AND (CD68+ OR CD14+)`, ≥ 200 genes/cell —
to the five local samples. **This is a 5-of-24 preview chosen by file size, not the
pre-registered audit, and it is not a cohort proportion.**

| sample | cells | myeloid | myeloid % | `FCGR2B` detection | 100-cell gate |
|---|---|---|---|---|---|
| OCSCC5 tumour | 387 | **2** | 0.5% | — | **FAILS** |
| OCSCC6 tumour | 578 | **2** | 0.3% | — | **FAILS** |
| OCSCC7 tumour | 5,678 | 301 | 5.3% | 0.458 | OK |
| OCSCC6 blood LD | 3,849 | 536 | 13.9% | 0.021 | OK |
| OCSCC7 blood LD | 9,992 | 7,445 | 74.5% | 0.206 | OK |

**Two of three tumours checked yield two myeloid cells.** If that rate holds across the eight,
far fewer than six pairs survive and the replication is **not evaluable**.

**The mechanism is depth, and it is the project's recurring failure mode.** Both blood samples are
CD11b+ *sorted*, so both should be overwhelmingly myeloid. One scores 13.9% and the other 74.5%.
The difference is not biology — it is that the frozen rule demands **co-detection of two or three
transcripts**, which fails in shallow cells. At a median of 1–7 genes per cell, nothing can
co-detect. **Applied to this cohort, the classifier measures sequencing depth.**

This is the third variant of one pattern: GSE139324 failed on **anatomy**, GSE226620 on **batch**,
and GSE309368 would fail on **depth**. In each case a technical property of the data, not biology,
governs myeloid recoverability.

**The classifier must not be relaxed to rescue this.** Loosening it would break comparability with
the Stage 1 counts and the Stage 3 pairs, which is the whole basis of a replication. A replication
run with different cell definitions is not a replication.

## 5. One signal that must not be treated as evidence

In the single patient with adequate cells in both compartments, OCSCC7, `FCGR2B` detection is
**0.458 in tumour against 0.206 in blood** — the same direction as the Stage 3 result.

**This is n = 1 and is not evidence of anything.** It proves the code path runs, nothing more
([[single-sample-validation-is-not-cohort-evidence]]). It is recorded so that it cannot later be
presented as a partial replication.

## 6. Recommendation

**Run the recoverability audit on GSE309368 anyway, with the 6-pair floor pre-registered first.**
The download is ~230 MB and the audit reuses existing code after an HDF5 conversion. Three of
eight tumours are measured; five are not, and the preview is not a cohort proportion. The
disciplined move is to pre-register the gate, measure all eight, and accept the verdict — exactly
as for the three earlier cohorts.

**Pre-register before downloading:** the replication is evaluable only if **≥ 6 patients** reach
≥ 100 myeloid cells in **both** compartments under the **unchanged** frozen classifier and
200-gene floor. Below 6, report `NOT EVALUABLE` — never a failed replication, since the test could
not have returned a significant result at n ≤ 5.

**Implementation:** convert the HDF5 files to MatrixMarket and run `paired_pseudobulk.R`
**unchanged**, rather than teaching the audited script a new format. Converting the data instead
of editing the script is the `CHANGELOG.md` D-11 lesson.

**If the gate fails,** the next candidate to inspect is `GSE293860` (bladder cancer, tumour and
blood matched by TCR, 106 samples) — T-cell-framed, so myeloid coverage is unverified and must be
checked before anything else. A broader search would then need to drop the requirement that the
cohort be head and neck.

## 7. A note on filenames

I guessed one supplementary filename from a sample title and got a 404: the title says
"OCSCC patient 5, tumor" while the file is `GSM9266348_HNSCC5_T_filtered_feature_bc_matrix.h5`.
**Supplementary filenames must be read from the metadata, never inferred from titles.**
