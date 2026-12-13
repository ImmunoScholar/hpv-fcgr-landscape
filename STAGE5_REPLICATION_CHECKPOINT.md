# Stage 5 checkpoint — replication attempt

**Verdict: `NOT EVALUABLE`. The pre-registered gate failed. No test was run and no claim is made
in either direction.**

Run 2026-12-13 against `STAGE5_REPLICATION_PREREG.md` §3, frozen before download.

## 1. The gate

**Required: ≥ 6 of 8 patients with ≥ 100 myeloid cells in BOTH compartments.
Measured: 4 of 8.**

| cell type | complete pairs (of 8) |
|---|---|
| **MONO_MAC** | **4** |
| NK | 0 |
| B | 0 |
| ASC | 0 |

At n = 4 the smallest attainable two-sided Wilcoxon signed-rank p is **0.125**. The test could not
have produced a significant result on any data, so **running it would have been meaningless** and
it was not run. This is `NOT EVALUABLE`, **not a failed replication.**

## 2. The cause was measured in advance and the prediction held

`STAGE5_REPLICATION_SEARCH.md` §4 predicted this from a 5-sample preview: the deposited matrices
are not cell-called (exactly 10,000 barcodes each) and depth varies ~4,000-fold, so the frozen
classifier — which requires co-detection of two or three transcripts — measures sequencing depth
rather than myeloid content. The preview found 2 myeloid cells in each of two tumours.

The full conversion ran cleanly (16 samples, 220 MB, all assertions passed, source sha256 recorded
in `CONVERSION_MANIFEST.tsv`). **The pipeline worked; the data could not support the design.**

## 3. What was NOT done, deliberately

- **The classifier was not relaxed.** Lowering the 200-gene floor or weakening the marker rule
  would have produced more "pairs" under different cell definitions, which is not a replication.
- **The 6-pair floor was not lowered.** It was fixed before download precisely so this outcome
  could not be renegotiated.
- **No partial or directional claim** from the 4 pairs, and none from the n = 1 OCSCC7 observation
  recorded in the search document.

## 4. Consequence for the project

**The Stage 3 result stands, unreplicated and labelled as such:** `FCGR2B` 9.18-fold higher in
tumour than blood myeloid cells, 21/21 patients, p = 9.54 × 10⁻⁷ in GSE139324 — **one cohort, no
independent confirmation.** Every statement of it must carry that.

The HPV-independence claim that a successful replication would have licensed **remains
unavailable.**

**Fourth cohort, fourth technical cause.** GSE139324 anatomy; GSE182227 nothing once anatomy is
held constant; GSE226620 batch (42-fold, p = 0.00013); GSE309368 depth. In none does HPV status
explain myeloid recoverability. This strengthens `STAGE1_CHECKPOINT.md` §11.5 — now the project's
most robust claim, supported in four independent datasets.

## 5. If replication is attempted again

The requirement is a paired blood-and-tumour cohort with **cell-called** matrices and comparable
depth between compartments. Next candidate to inspect: `GSE293860` (bladder, tumour and blood
TCR-matched, 106 samples), T-cell-framed so myeloid coverage is unverified. Depth per compartment
must be checked **before** download next time — that check cost 220 MB here and would have cost
nothing from the metadata-plus-one-file preview that was already done.
