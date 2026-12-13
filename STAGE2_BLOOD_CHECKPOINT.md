# Stage 2 checkpoint — blood arm

**Verdict: `COMPLETE — BOUNDED NULL`. The pre-registered analysis ran exactly as frozen and
found no detectable difference. The bound is weak, and the reason it is weak is itself the
most useful result this project has produced.**

Run 2026-12-11 against `STAGE2_BLOOD_PREREG.md`, frozen earlier the same day before any value
was computed. No threshold was changed. One documentation error in the pre-registration was
found and is logged as `CHANGELOG.md` D-9; it did not affect any test.

---

## 1. What was asked

Does activating/inhibitory Fcγ receptor expression in circulating monocytes differ between
HPV+ and HPV− HNSCC patients? Unit of analysis: the patient. GSE139324 PBMC, 18 HPV− v 8 HPV+.

## 2. Primary result

Monocytes, `FCGR1A`/`FCGR2A`/`FCGR3A`, exact two-sided Mann-Whitney, BH across the three.

| Gene | n (− / +) | mean log2CPM HPV− | HPV+ | p | p (BH) | rank-bis | implied d | detection |
|---|---|---|---|---|---|---|---|---|
| `FCGR1A` | 18 / 8 | 5.864 | 5.603 | 0.4285 | 0.7648 | +0.208 | +0.37 | 0.203 |
| `FCGR2A` | 18 / 8 | 6.931 | 6.933 | 0.7648 | 0.7648 | +0.083 | +0.15 | 0.374 |
| `FCGR3A` | 18 / 8 | 8.240 | 8.575 | 0.6049 | 0.7648 | −0.139 | −0.25 | 0.250 |

Positive rank-biserial = higher in HPV−. **Nothing is significant, before or after
correction.** Every patient contributed: monocytes met the 100-cell rule in **26 of 26**
(range 216–1,084), so the full 18 v 8 survived with no attrition.

Secondary, outside the BH correction: `FCGR2B` 3.623 v 3.293, p = 0.4954, rank-bis +0.181
(d = +0.32), **detection 0.041**. As pre-registered, that rate is quoted with every mention,
and no activating:inhibitory ratio is reported — at 4% detection the inhibitory arm of such a
ratio would rest on roughly 20 of 500 cells per patient.

## 3. The pre-registered prediction was confirmed

`STAGE2_BLOOD_PREREG.md` §6 declined a directional prediction and predicted **magnitude**
instead: all primary effects would be **d < 0.8**, so a bounded null was the expected outcome.

**Observed: |d| = 0.37, 0.15, 0.25. Largest 0.373. The prediction holds.**

This is the first prediction in this project to survive contact with data. The two that failed
(`CHANGELOG.md` D-6 and Stage 1 prediction #1) both applied a plausible biological argument to
the wrong statistic. Predicting magnitude rather than direction worked because it did not
require knowing which way the biology runs.

## 4. What the null does and does not establish

**The honest statement:** no difference of **d ≥ 1.3** is detectable at 0.80 power with 18 v 8,
so effects at or above that size are excluded. Nothing smaller is.

**The observed point estimates sit far below the bound.** |d| ≤ 0.37 against a bound of 1.3.
That is fully consistent with a real but small systemic difference that this design cannot see.
**Absence of a difference is not established and must not be claimed.** Against the largest
observed effect, this analysis had **0.13 power**.

### What it would take to answer the question

Noether's formula for the Wilcoxon-Mann-Whitney test, 0.80 power, α = 0.05 two-sided, at the
largest observed effect (d = 0.37):

| Design | N required |
|---|---|
| At this cohort's 2.25:1 ratio | **284** (197 HPV− v 87 HPV+) |
| Balanced 1:1 | **242** (121 v 121) |

Against this project's best possible assembly — **14 HPV− v 46 HPV+** pooled across five
cohorts, the ceiling established in `STAGE0_REENTRY.md` §4 — power at d = 0.37 is **0.22**.

**The cohort would need to be roughly nine times larger than anything this project can
assemble.** That is not a shortfall in this analysis; it is a property of the question. A
patient-level FcγR expression contrast at the effect sizes actually present in blood is not
answerable with the single-cell HNSCC data that exists.

## 5. Exploratory and not evaluable

**NK cells** (G0.3 not met at Stage 1, so exploratory and outside the BH correction). 13 v 5
patients met the 100-cell rule. `FCGR1A` p = 0.2460, `FCGR2A` and `FCGR3A` p = 0.3873. Nothing
significant; n = 5 in the smaller arm makes this uninformative either way.

**B cells: 0 of 18 HPV− and 4 of 8 HPV+ patients reached 100 cells. ASC: 0 of 26.** Both were
declared not evaluable before the run and **are reported as not evaluable, not as nulls.**

The B-cell asymmetry is worth flagging and nothing more. It runs in the **same direction** as
the tumour observation in GSE182227 (B fraction 0.72% HPV− v 2.02% HPV+ after dropping the
CD45-sorted patients, `STAGE1_CHECKPOINT.md` §10.8) — two cohorts, two compartments, one
direction. **This is not a test and cannot be made into one here.** The pre-registration
forbids adding a cell type after seeing the data; testing it requires its own pre-registration
on data not used to generate the hypothesis.

## 6. Sanity checks

| # | Check | Result |
|---|---|---|
| 1 | 26 PBMC samples, 26 patients recovered | PASS — script refuses any other count |
| 2 | Healthy-donor and TIL samples excluded | PASS — verified on fixture decoys |
| 3 | `FCGR3A` higher in NK than monocytes | PASS — 0.735 v 0.250, unambiguous in blood (it was a near-tie in tumour, Stage 1 check 5 PARTIAL) |
| 4 | `FCGR2B` higher in B than monocytes | PASS — 0.203 v 0.041 |
| 5 | `FCGR3B` near zero in blood monocytes | PASS — 0.009, correctly excluded at Gate 0 |
| 6 | Minimum attainable p reproduced | PASS — 1.28 × 10⁻⁶ at 18 v 8 |
| 7 | Thresholds match the frozen document | PASS — hard-coded, no flags to change them |
| 8 | Scripts self-tested before handover | PASS — fixture caught decoys, count assertions, falsification trigger, and a prereg-contradiction flag |

### 6.1 Provenance — recorded to a file at run time

Stage 1 check 7 failed because no hashes were recorded, and had to be closed retrospectively.
This time `results/stage2/PROVENANCE.sha256` was written **during** the run, so the hashes do
not post-date the result. Verify with `sha256sum -c PROVENANCE.sha256` from the project root.

| sha256 (first 16) | File |
|---|---|
| `085e94c27f1b7b17` | `results/stage2/blood_pseudobulk.tsv` (1,352 rows × 13 cols) |
| `8065cc97f14f7be2` | `scripts/blood_pseudobulk.R` |
| `d32efc8c5e5c7e50` | `scripts/blood_test.py` |
| `14ab614bd72f4e03` | `results/stage0/patient_metadata.tsv` (18 HPV−, 8 HPV+) |

Shape verified independently of the scripts: 1,352 rows = 26 patients × 4 cell types × 13 genes;
26 `MONO_MAC`/`FCGR2A` rows, mean 556 monocytes per patient.

---

## 7. Confounds, restated because the result is a null

A null does not retire the confounds; it means they were never tested.

1. **Smoking, age and stage are not in GEO's records for this series** and could not be
   adjusted for. HPV+ and HPV− HNSCC patients differ systematically in all three.
2. **Blood monocytes are not tumour macrophages.** Nothing here speaks to the intratumoural
   compartment, which is what the original proposal was about.
3. **18 v 8, one cohort, one site.** No replication exists — GSE182227 has no blood.
4. The subsite confound that ended Stage 1 genuinely does not apply. That is what this arm
   fixed, and it is the only thing it fixed.

## 8. Where the project stands

- **Stage 1: `FAIL`** on both tumour cohorts. No cell type clears G0.2 and G0.3 in both arms.
- **Stage 2 blood: `COMPLETE`, bounded null**, bound d = 1.3, observed |d| ≤ 0.37.
- **Remaining tumour option:** GSE226620 + GSE182227, 11 v 25, 0.55 power at d = 0.8 — and
  **0.22 at the effect size blood actually showed.** It carries three unretired risks
  (unmeasured myeloid recoverability, three-chemistry harmonisation, and ancestry mixing that
  matters unusually much for `FCGR2A`/`FCGR3A` polymorphisms).

**The substantive findings of this project are not FcγR effect estimates. They are:**

1. **HPV status is inseparable from anatomical subsite in HNSCC scRNA-seq**, and the apparent
   collapse of the HPV+ intratumoural myeloid compartment is an anatomical artefact — healthy
   tonsil supplies 5–31 myeloid cells, the same range as the failing HPV+ tonsillar tumours
   (`STAGE1_CHECKPOINT.md` §2.2). Confirmed independently in GSE182227, where myeloid share is
   8.07% v 7.80% once anatomy is held constant.
2. **The effect sizes present in blood require ~250–285 patients.** No assembled single-cell
   HNSCC cohort is within an order of magnitude of that.

Both are negative results, both are quantified, and both would have been invisible without the
gates. The gates did their job: they stopped three underpowered analyses from being written up
as findings.

## 9. What must not happen next

- No threshold in `STAGE2_BLOOD_PREREG.md` may be moved now that this output exists.
- The B-cell signal may not be tested on this data.
- No subgroup, gene (`FCGR2C`, `FCGRT`) or monocyte subdivision may be added to this arm.
- The null may not be reported as "no difference", only as bounded at d = 1.3.
