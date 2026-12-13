# Stage 2, blood arm — pre-registration

**Frozen 2026-12-11, before any pseudobulk value was computed.** The only numbers that existed when
this was written are cell *counts* and *detection rates* from the Stage 1 audit
(`STAGE1_CHECKPOINT.md`, `results/stage1/pbmc_g03_evaluation.txt`). No expression estimate, no
group mean, no p-value for any gene existed. Nothing below may be changed after the first run; a
change goes in `CHANGELOG.md` as a deviation, with the direction it moves the result stated first.

---

## 1. Why this analysis exists

Stage 1 failed both tumour cohorts because HPV status is inseparable from anatomical subsite in
HNSCC, and the HPV+ arm's intratumoural myeloid compartment collapses as a consequence
(`STAGE1_CHECKPOINT.md` §2.2, §10.2). **Blood has no anatomical subsite.** GSE139324 carries paired
PBMC for all 26 patients, and that compartment is the only one in this project to meet G0.3 in both
arms — 18/18 HPV− and 8/8 HPV+ for monocytes, with every patient above 216 cells.

**This replaces an intratumoural claim with a systemic one.** It is a narrower question than the
original proposal and must be reported as such.

## 2. Question and unit of analysis

Does the expression of activating and inhibitory Fcγ receptors in **circulating monocytes** differ
between HPV+ and HPV− HNSCC patients?

- **Unit of analysis: the patient.** n = 26 (18 HPV−, 8 HPV+). Cells are never treated as
  independent replicates.
- **Cohort:** GSE139324 PBMC samples only. Tumour samples are not used in this arm. The 11
  healthy-donor samples are a **reference, not a comparison arm** (6 PBMC, and 5 tonsil which are
  excluded here).

## 3. Statistic

Per patient, per cell type:

1. Classify cells with the **frozen marker rules** of `STAGE0.md` §3.2, unchanged — the same code
   that produced the Stage 1 counts.
2. Keep cells passing the permissive feature floor (≥ 200 detected symbols). No mito filter, no
   upper bound.
3. **Sum raw counts** across the patient's cells of that type, per gene.
4. Convert to **CPM on the pseudobulk total**, then `log2(CPM + 1)`.

Summing counts and normalising once is chosen over averaging per-cell normalised values, which
weights low-depth cells equally with high-depth ones. A patient contributes a value for a cell type
only if they have **≥ 100 cells** of it — the G0.3 figure, applied here as an inclusion rule.

**Also reported per patient, as transparency not as the test statistic:** cells used, pseudobulk
library size, and fraction of cells with non-zero counts for each gene.

## 4. What is tested, and what is only described

| Cell type | Status | Basis |
|---|---|---|
| **Monocytes** (`MONO_MAC`) | **PRIMARY — tested** | G0.3 met in both arms, 18/18 and 8/8 |
| NK | **Exploratory — tested, labelled exploratory** | G0.3 not met: 11/18 and 5/8. Restricted to patients with ≥ 100 cells, so n falls to 11 v 5 |
| B | **Not evaluable** | 0/18 HPV− reach 100 cells |
| ASC | **Not evaluable** | 0/26 reach 100 cells; medians 2 and 1 |

"Not evaluable" is reported as such and **never as a null result.**

**Genes.** Primary set, monocytes: **`FCGR1A`, `FCGR2A`, `FCGR3A`** — three tests.

Secondary, reported with a mandatory caveat: **`FCGR2B`**. Its detection in blood monocytes is
**0.031** (measured at Stage 1). It is the only inhibitory receptor, so the activating:inhibitory
*balance* framing depends on it, and at 3% detection a patient-level estimate rests on roughly 18
of 584 cells. **Any ratio using `FCGR2B` as denominator must carry its detection rate and interval
in the same sentence.** No ratio is a primary outcome.

`FCGR3B` is excluded: struck at Gate 0 (fact #24) and measured at 0.009 in blood monocytes.

## 5. Test and error control

- **Exact two-sided Mann-Whitney**, α = 0.05. No normality assumption; n = 8 in the smaller arm.
- **Benjamini-Hochberg across the 3 primary gene tests.** The exploratory NK tests and the
  `FCGR2B` test are **not** pooled into that correction and are reported separately as exploratory.
- **Effect size:** rank-biserial correlation, with a bootstrap interval — **but see
  `CHANGELOG.md` and [[bootstrap-invalid-for-thresholded-statistics]]: the point estimate must be
  checked to lie inside its own interval**, and if the statistic involves any hard cut-off the
  bootstrap is reported as invalid rather than quoted.
- **Reporting duty R0.2, mandatory:** for every non-significant result, report the **minimum
  detectable effect** at 0.80 power for 18 v 8, so a null is bounded rather than asserted.

## 6. Power, and a falsifiable prediction about it

Exact Mann-Whitney, 18 v 8, α = 0.05 two-sided: smallest attainable p = **1.28 × 10⁻⁶**; power
**0.41** at d = 0.8, **0.58** at d = 1.0, **0.90** at d = 1.5.

**Pre-registered prediction, stated before computing anything.** I have no grounded directional
prior for HPV status and monocyte FcγR expression, and I am not inventing one — the previous two
prediction failures in this project both came from applying a plausible-sounding argument to the
wrong statistic. The tests are therefore **two-sided with no predicted direction.**

What I will predict is **magnitude**: effects in blood will be **small, d < 0.8**, because blood is
distal to the tumour and FcγR expression on circulating monocytes is dominated by monocyte subset
composition rather than by tumour viral status. **So the most likely outcome of this analysis is a
bounded null, not a positive finding.** If any primary gene shows d ≥ 1.0, this prediction is
falsified and that must be recorded as such.

This prediction is about the data, it was made before seeing it, and it can be wrong.

## 7. Confounding — what this design does and does not fix

**Fixed:** anatomical subsite. Blood is not tissue, so the confound that ended Stage 1 does not
apply.

**Not fixed, and must appear in every result sentence:**

1. **Patient characteristics.** HPV+ and HPV− HNSCC patients differ systematically in smoking, age
   and stage. GSE139324's metadata carries HPV and subsite; smoking is **not** in the GEO records,
   so it cannot be adjusted for. A systemic difference cannot be attributed to the virus itself.
2. **Blood monocytes are not macrophages.** `CHANGELOG.md` D-1 forbids claims distinguishing
   monocytes from macrophages. In blood the compartment *is* monocytes, which makes the label
   accurate here — but it also means **nothing in this arm speaks to tumour macrophages.**
3. **Arm imbalance**, 18 v 8.
4. **One cohort, one site.** No replication is available for this arm; GSE182227 has no blood.

## 8. Pre-registered interpretation rules

| Outcome | How it is reported |
|---|---|
| A primary gene significant after BH, d ≥ 0.8 | A systemic difference in that receptor, with §7 confounds stated in the same sentence |
| Nothing significant | A **bounded null**: "no difference of d ≥ X detectable at 0.80 power with 18 v 8", X supplied by R0.2 |
| `FCGR2B` significant | Reported only with its 0.031 detection rate alongside; never as a balance claim on its own |
| NK significant | Labelled exploratory, n = 11 v 5, not BH-corrected with the primary set |
| Any cell type below the 100-cell rule | **Not evaluable.** Never a null |

**No subgroup, no cell type, no gene may be added after the first run.** Adding `FCGR2C` or
`FCGRT`, or splitting monocytes into classical and non-classical, are all new hypotheses requiring
their own pre-registration.

## 9. Execution

Two scripts, deliberately separated so the pseudobulk can be inspected without seeing a p-value:

1. `scripts/blood_pseudobulk.R` — reads the 26 PBMC GSM matrices, classifies cells, writes
   per-patient pseudobulk. **Computes no test.**
2. `scripts/blood_test.py` — applies §3–§5 to that output. Thresholds hard-coded from this
   document; they are not parameters.

Both are self-tested on synthetic fixtures before being run on real data.
