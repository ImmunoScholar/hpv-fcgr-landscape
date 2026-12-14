# Stage 9 — is the `FCGR2B` increase a composition artefact?

**Frozen 2026-12-14, before any stratified value was computed.**

## 1. The question, and why it is the right last one

Stage 3 compared `MONO_MAC` cells between blood and tumour. That class pools **blood monocytes**
with **tumour macrophages**. Tissue macrophages are a different cell state from circulating
monocytes, so the 9.18-fold `FCGR2B` increase could arise two ways:

- **Within-cell-state:** comparable myeloid cells carry more `FCGR2B` in tumour. The finding stands.
- **Composition:** the tumour compartment simply contains more macrophage-like cells, which are
  `FCGR2B`-high, while blood contains monocyte-like cells, which are not. **The finding would then
  be a restatement of the fact that tumours contain macrophages.**

**This is the most serious outstanding threat to the project's one positive result.** Nothing in
Stages 3–8 addresses it.

## 2. Relationship to CHANGELOG D-1

D-1 forbids monocyte-versus-macrophage **claims** in this project, because single-cell expression
cannot resolve ontogeny. That stands. **This stage makes no such claim.** Marker-based strata are
used only as a **control**, to ask whether the compartment difference survives within
transcriptionally comparable cells. The conclusion permitted is about composition as an
explanation, not about the identity of the cells.

## 3. Design

GSE139324, the **same 21 pairs** as Stage 3, frozen classifier, 200-gene floor, patient as the
unit, exact Wilcoxon signed-rank, D-14 magnitude floors. Per-cell CP10K within cell.

**Stratification markers, chosen for non-circularity** — none appears in the frozen classifier
(`LYZ`, `CD68`, `CD14`):

- **Macrophage-like:** `C1QA`, `C1QB`, `APOE`, `TREM2`, `MRC1`
- **Monocyte-like:** `FCN1`, `S100A8`, `S100A9`, `SELL`, `VCAN`

Each myeloid cell receives a mean CP10K score for each set and is assigned to the higher-scoring
stratum. Cells scoring zero on both are reported separately as **unassigned**, never forced into a
stratum.

**Primary test: the paired tumour − blood `FCGR2B` difference computed separately within the
monocyte-like stratum and within the macrophage-like stratum**, each requiring ≥ 30 cells in both
compartments per patient.

## 4. Pre-registered interpretation — fixed before any value exists

| Outcome | Conclusion |
|---|---|
| `FCGR2B` higher in tumour in **both** strata, \|diff\| ≥ 0.5 | **Not explained by composition.** The Stage 3 result survives its most serious challenge |
| Higher in **neither** stratum once stratified | **Composition explains it.** Stage 3's headline must be rewritten as a compositional statement |
| Higher in the macrophage-like stratum only | **Partly compositional.** Reported as such, with both numbers |
| Too few patients clear 30 cells per stratum | **NOT EVALUABLE**, as in Stage 5. Never a pass |

**Stage 4's lesson applies** (`CHANGELOG.md` D-18): a criterion justified by how a fixture was built
is calibrated on an artefact. The strata here are defined by published marker sets, not tuned, and
the thresholds come from the frozen D-14 convention. No new threshold is introduced.

**Expected outcome, stated now:** Stage 3 found `FCGR2B` up in **21 of 21 patients**, which is hard
to produce from composition alone unless the compositional shift is equally universal. I expect the
increase to survive in both strata. **If it does not, the project's headline changes**, and that
will be reported as prominently as the original finding.

## 5. Forbidden

- Any claim about monocyte versus macrophage identity or ontogeny (§2, D-1).
- Relaxing the 30-cell floor or the D-14 magnitude floors.
- Reporting an unassigned-cell result as if it were a stratum.
- Any HPV comparison.

## 6. Execution

`scripts/fcgr2b_composition.R` then the existing paired test. No new download.
