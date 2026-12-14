# Change control

Every deviation from the frozen Stage 0 specification is recorded here with what was wrong, how it
was found, and what changed as a result. Corrections are appended. Errors stay in the record and
are not silently overwritten.

---

## D-1 — G0.3 operationalised on one myeloid compartment, not two

**Date:** 2026-12-10
**Found by:** drafting `STAGE1_CHECKPOINT_TEMPLATE.md`, which required the verdict table to map
measured outcomes onto the criterion as written and exposed that it cannot be done.

**The inconsistency.** `STAGE0.md` §0 criterion G0.3 reads "For each of **monocytes, macrophages**
and NK cells, per patient, ≥ 100 cells of that type…" — three cell types. But
`scripts/g02_g03_recoverability_audit.R` §marker definitions defines a single combined
`MONO_MAC` type (`LYZ`+ and either `CD68`+ or `CD14`+). The script therefore **cannot evaluate the
criterion as written.** Left alone, this is exactly the failure mode where a gate passes or fails
for a reason unrelated to the question it was meant to ask.

**Why the script is right and the criterion was wrong.** Separating tumour monocytes from
macrophages is a clustering and annotation task: the markers overlap heavily, the states are a
continuum, and detection-based rules on a filtered matrix cannot do it reliably. Stage 1 is a
counting audit whose purpose is to establish whether a substrate exists at all. Demanding an
annotation-grade split at the counting stage asks the wrong question of the wrong stage.

**The change.** G0.3 is operationalised at Stage 1 over **one myeloid compartment** (`MONO_MAC`),
NK, and — for G0.2's sake — ASC and B. The monocyte/macrophage split moves to Stage 2, where
clustering makes it answerable, and carries its own threshold set there.

**Admissible range, stated before re-measuring, per the standing rule.** The combined compartment
can only be larger than either of its parts, so this change can only make G0.3 *easier* to pass.
That is a weakening, and it is recorded as one. Predicted direction: the combined `MONO_MAC` count
exceeds the ≥ 100 threshold in more patients than a monocyte-only or macrophage-only count would.
Concretely, the single validation sample gave `MONO_MAC` = 309 (`STAGE0.md` §3.4); a split would
put each part below that, and plausibly one part below 100.

**What this forbids.** No claim may be made at Stage 1 about monocytes *as distinct from*
macrophages, in either direction. Any statement of the form "monocytes but not macrophages show X"
requires the Stage 2 split and is not licensed by anything measured at Stage 1. The FcγR balance
reported from Stage 1 is a myeloid-compartment quantity.

**Files changed:** `STAGE0.md` §0 (G0.3 wording, with a pointer here),
`STAGE1_CHECKPOINT_TEMPLATE.md` (verdict table and §3.2 rows). The audit script is unchanged —
it was already correct.

---

## D-2 — Stage 1 audit never covered GSE182227

**Date:** 2026-12-11
**Found by:** writing the Stage 1 checkpoint report, whose §3.4 asked for the GSE182227 numbers and
had none to put there.

**The gap.** `STAGE0.md` §6 lists as a Stage 1 deliverable "per-patient counts of ASCs, B cells,
monocytes/macrophages and NK cells **in both cohorts**". But
`scripts/g02_g03_recoverability_audit.R` discovers samples by globbing `*_matrix.mtx(.gz)` and
reading per-GSM triplets — the GSE139324 layout. GSE182227 is a **single merged 540 MB matrix**
whose sample identity exists only in the barcode prefix (`STAGE0.md` fact #18), so the script
cannot read it at all. It was never pointed at that cohort, and could not have been. The omission
is a planning gap: one cohort's audit was specified and only the other's loader was written.

**Correction, 2026-12-11, to the first version of this entry.** That version claimed the script
"silently audited only one cohort, because globbing a directory that contains no matching files
yields an empty set rather than an error". **That was false, and it was my error.** Tested
directly: pointed at an empty directory the script exits **1** with
`Error: no *_matrix.mtx(.gz) files found in …` and **writes no output file**. Line 67 already holds
`if (!length(mtx_files)) stop(...)`. The empty-set guard this project worries about was present and
works.

The false claim came from a measurement artefact worth recording. I had been testing exit codes
with `wsl -- bash -lc '… ; echo "$?"'`, and the outer shell **expanded `$?` before WSL ever ran**,
so every reading came back as the literal string `0`. The giveaway was a control: `false -> 0` and
`(exit 7) -> 0`, plus a heading containing `\$?` printing as "does 0 work here at all?". Re-run from
a **script file** instead, the controls behave (`false` → 1, `(exit 7)` → 7) and R is well behaved
too (`quit(status=3)` → 3, `stop()` → 1). This is the documented `wsl -- bash -lc` quoting trap;
I walked into it and nearly wrote a fabricated environment finding into the project record.

**Why this is the most consequential item in the Stage 1 report.** Mandated change 9 made
GSE182227 the **subsite-controlled test cohort** — the only one where HPV can be separated from
anatomy. The cohort whose audit was skipped is the cohort the project now depends on.

**The change.** A second loader is required: read the merged matrix once, split columns by barcode
prefix, sum a patient's fractions, exclude `norm`/`BOT`/`LN` samples per `STAGE0.md` §3.3, and emit
the same columns as the existing audit so the two are directly comparable. Thresholds are unchanged
— G0.2 and G0.3 apply as frozen in §0, with the arm sizes of that cohort (11 HPV+ / 5 HPV−).

**Guard requirement, carried to the new loader:** it must fail loudly and write nothing on an empty
sample set, and additionally assert that the number of patients recovered from barcode prefixes is
**16**, with arms of **11 HPV+ / 5 HPV−**, after `norm`/`BOT`/`LN` exclusion. The existing script's
equivalent guard was verified working (see the correction above), so the pattern to copy is line 67.

**Files to change:** a new `scripts/g02_g03_audit_gse182227.py`. No change needed to
`scripts/g02_g03_recoverability_audit.R` — its guards are sound.

---

## D-3 — Sanity check 5 wording, and a G0.3 threshold ambiguity

**Date:** 2026-12-11
**Found by:** running sanity check 5 against the full cohort.

**Two separate defects, both in wording I wrote, neither resolved by changing a threshold.**

**(a) Check 5 is too strict for a combined myeloid compartment.**
`STAGE1_CHECKPOINT_TEMPLATE.md` §4 check 5 requires "`FCGR3A` highest in NK". Measured medians:
mono/mac **0.368**, NK **0.349** — effectively tied, with NK an order of magnitude above B (0.012)
and ASC (0.087). This is expected biology, not an indexing error: CD16 is expressed by
non-classical monocytes, and D-1 merged monocytes and macrophages into one compartment that
therefore contains them. The check's discriminating power lives in its other three clauses, all of
which passed cleanly. Recorded as a PARTIAL in `STAGE1_CHECKPOINT.md` §4 rather than rewritten.

**(b) G0.3's ≥ 100-cell threshold does not say whether it applies to a detection-based floor or to
an annotated count.** The Stage 1 audit measures the former — conjunctive marker detection on a
sparse filtered matrix, which `STAGE0.md` §6 assumption 5 already called "a floor on
recoverability, not a cell-type annotation". So the criterion was evaluated against a quantity that
is systematically lower than the one its number was chosen for.

**This ambiguity is NOT used to overturn the `FAIL`.** A re-measurement by clustering would raise
the counts, which is the direction that favours the result we want — the suspicious direction. Per
the standing rule it would need its admissible range and predicted direction fixed in advance and
would be a *different* measurement, not a correction of this one. The verdict stands on the
criterion as operationalised.

**What is recorded for future stages:** any threshold on a cell count must state the counting
method it applies to. Stage 2's thresholds will be written against clustered annotations and are
not comparable to Stage 1's.

---

## D-4 — `STAGE0.md` §3.3's exclusion rule was wrong: `OP35BOT` is a tumour, not a margin

**Date:** 2026-12-11
**Found by:** writing the GSE182227 loader and joining the 24 barcode prefixes to the 24 GEO
sample records.

**The error.** §3.3 says margin/`norm`, **`BOT`** and `LN` samples are "excluded from the primary
tumour comparison". `BOT` is **base of tongue** — an oropharyngeal subsite, i.e. the primary tumour.
GEO lists OP35's three samples as `OP35-tumor`, `OP35-LN` and `OP35-normal`, and the barcode file
contains **no bare `OP35` prefix**: the prefixes are `OP35BOT`, `OP35LN`, `OP35norm`. So `OP35BOT`
*is* `OP35-tumor`.

Applying §3.3 as written would have **deleted OP35's tumour while keeping its adjacent normal and
its metastatic lymph node** — exactly inverted, and it would have silently dropped one of the 11
HPV+ patients from the only subsite-controlled cohort.

**The change.** The inclusion rule is now tissue-based, not string-based: keep `tissue: tumor`,
exclude `adjacent normal tissue` and `metastatic lymph node`, as GEO labels them. In prefix terms:
keep `OP35BOT`; exclude `*norm` and `OP35LN`. Implemented as `PREFIX_MAP` + `INCLUDE_TISSUE` in
`scripts/g02_g03_audit_gse182227.py`, with the tissue of every prefix taken from the GEO record now
stored at `data/raw/GSE182227_gsm_metadata.txt`.

**Direction of the error:** this *adds* a patient relative to the written rule, so it is a change
that favours the project. It is not threshold-shopping — it corrects a mislabelling of what the
sample *is*, established from the data source independently of any cell count, and no cell count
from this cohort had been computed when it was found. The count it affects was never measured under
the old rule.

**Files changed:** `STAGE0.md` §3.3 (correction note),
`scripts/g02_g03_audit_gse182227.py` (new).

---

## D-5 — G0.2's patient counts for GSE182227, pre-registered

**Date:** 2026-12-11, **before** the GSE182227 matrix was read.

**Why needed.** `STAGE0.md` §0 states G0.2 as absolute counts — ≥ 14 of 18 HPV− and ≥ 6 of 8 HPV+ —
which are the discovery cohort's arm sizes. GSE182227 has **5 HPV− and 11 HPV+**, so the criterion
has no defined value there. G0.3 needed no translation: it was already written as a fraction
(≥ 75% per arm).

**The rule, fixed now:** **≥ 75% of patients in each arm, rounded up** → **4 of 5** HPV− and
**9 of 11** HPV+.

**Why 75% and not something else.** It is not a new number. It is the figure G0.3 already uses, and
it is the closest single fraction to G0.2's two original ones (14/18 = 77.8%, 6/8 = 75.0%). Taking
the lower of the two is the conservative choice between them for the HPV− arm.

**Timing, which is the point.** This is written while the GSE182227 cell counts **do not exist**:
the loader has been run only against a synthetic fixture, never against the real matrix. Choosing
the rule now is the opposite of moving a threshold to fit a result. If it were chosen after the
audit it would be worthless, whatever number it took.

**Admissible range and predicted direction, stated before measuring.** ASC counts per patient are
expected to be **lower** than GSE139324's, not higher: GSE182227 is unsorted whole tumour, so immune
cells are a minority of each library, whereas GSE139324 was CD45+-enriched. G0.2 is therefore
**predicted to fail** in GSE182227 as well. Myeloid cells are the open question — unsorted tissue
may yield more of them in absolute terms than a CD45+ sort did in the lymphoid-site HPV+ arm. **The
prediction that matters: if G0.3 passes anywhere in this cohort, it passes for mono/mac.**

**Files changed:** `scripts/evaluate_gate1.py` (`G02_COUNTS`, `--cohort`).

---

## D-6 — D-5's ASC prediction was falsified; the prediction that mattered held

**Date:** 2026-12-11, after the GSE182227 audit.

**What D-5 predicted, written before the matrix was read:**

1. "ASC counts per patient are expected to be **lower** than GSE139324's… G0.2 is therefore
   **predicted to fail** in GSE182227 as well."
2. "**If G0.3 passes anywhere in this cohort, it passes for mono/mac.**"

**Outcome.** (2) **confirmed** — mono/mac reached 5/5 HPV− and 7/11 HPV+, ahead of ASC (2/5, 6/11),
B (1/5, 6/11) and NK (0/5, 2/11) by a wide margin. G0.2 did fail, as predicted. But the *reasoning*
in (1) was wrong, and in the opposite direction: ASC counts are far **higher** here — medians **162**
HPV− and **118** HPV+, against **15** and **22** in GSE139324. The HPV− arm cleared G0.2 at 4/5,
the first arm anywhere in this project to clear it.

**The error.** I reasoned that unsorted whole tumour dilutes immune cells relative to a CD45+ sort,
which is true as a *fraction*, and then applied it to a criterion written on *counts*. GSE182227's
libraries are 2–5× larger (2,274–7,078 cells per patient against roughly 1,300–2,000 in
GSE139324's TIL samples), so a smaller share of a much larger library is a larger absolute number.

**How to apply:** when predicting whether a count threshold will be met, reason about the count —
share × library size — not about the share alone. A prediction about enrichment is not a prediction
about yield. This is the second prediction error in this project with the same shape as
[[single-sample-validation-is-not-cohort-evidence]]: a quantity that was correct in itself was
applied to the wrong statistic.

**Effect on the verdict: none.** The thresholds were fixed in D-5 before the data was read and
nothing was altered after it. The prediction being wrong is recorded, not repaired.

---

## D-7 — GSE226620 patient count was inflated by double-counting TCR libraries

**Date:** 2026-12-11. **Direction: this weakens the Stage 0 re-entry verdict.** Stated first,
per the change-control rule.

`STAGE0_REENTRY.md` §3 recorded GSE226620 as **10 HPV− / 20 HPV+**. The true figure is
**6 HPV− / 14 HPV+**. The series holds 30 GSM records, but only 20 are gene-expression
libraries; `GSM7157425`–`GSM7157434` are **TCR libraries from patients already counted**
(`library_strategy: OTHER`, no supplementary matrices). I counted ten patients twice.

Confirmed three independent ways: the GEX records themselves, the series'
`!Series_overall_design` ("6 were HPV negative and 14 were HPV positive"), and the paper
(PMID 38857913): "biopsies from 14 patients with HPV-positive and 6 patients with
HPV-negative OPSCC".

**What the error cost.** My claim that this cohort's HPV− arm "exceeds every other cohort
combined" is **false** — 6 against 8. It remains the largest single contributor, by one patient.
Power figures corrected: GSE226620 + GSE182227 from 15 v 31 to **11 v 25** (0.67 → **0.55** at
d = 0.8); five-cohort pool from 18 v 52 to **14 v 46** (0.80 → **0.71**). **No design in this
project now reaches 0.80 power at d = 0.8.**

The pre-registered G0.2 counts in §5.4 were restated from the unchanged ≥ 75%-per-arm rule:
8 of 10 / 15 of 20 become **5 of 6 / 11 of 14**. The rule did not move; only the arm sizes were
wrong. Had the cohort been downloaded first, the evaluation would have run against thresholds
derived from the wrong denominators.

**Why it happened.** I counted GSM records matching a tissue and HPV field without checking
`library_strategy`. The same mistake would not have survived a download — the TCR records have
no matrices — but it propagated through three documents first. Lesson added to project memory:
count the records that carry the data, not the records that carry the metadata.

### Two metadata traps found in the same pass

1. **An HPV label correction postdates the paper.** `!Series_overall_design` carries an
   `[Aug-07-2025]` update swapping the HPV calls of `GSM7080432`, `GSM7080433` (positive →
   negative) and `GSM7080442`, `GSM7080443` (negative → positive). **Any reanalysis published
   before August 2025, the 2024 paper included, used four mislabelled samples.** The metadata
   fetched on 2026-12-11 is post-correction and is what is recorded.
2. **The correction was applied only to the expression records, so the series contradicts
   itself.** `GSM7080442` says P27 is HPV+; that patient's TCR record `GSM7157430` still says
   HPV−. Same for P28. **Joining HPV status through the TCR records would mislabel two of the
   fourteen HPV+ patients.** HPV status must be read from the GEX records only.

### Resolved in the same pass

Open item 1 of the re-entry — whether the GSE226620 biopsies are treatment-naive — is
**resolved favourably**: "tonsil or base of tongue tumor biopsies **prior to immunotherapy**".
10 of the 20 patients later entered a neoadjuvant trial, which is a selection consideration, not
a treatment effect on the sampled tissue. A **new** confound was found instead: the cohort is
Korean (Severance Hospital, Seoul) while GSE139324 and GSE182227 are North American, and
`FCGR2A` (H131R) and `FCGR3A` (V158F) carry functional polymorphisms with ancestry-varying
frequencies. For an FcγR project that is substantive, not a formality.

## D-8 — Stage 2 blood arm pre-registered before any value was computed

**Date:** 2026-12-11. `STAGE2_BLOOD_PREREG.md` was frozen with only Stage 1 **cell counts and
detection rates** in hand. No expression estimate, group mean or p-value existed for any gene.

Primary: monocytes, `FCGR1A`/`FCGR2A`/`FCGR3A`, exact two-sided Mann-Whitney, BH across those
three, 18 v 8. `FCGR2B` is secondary and excluded from that correction because its detection in
blood monocytes is **0.031**. B and ASC are declared **not evaluable**, never null.

**Pre-registered prediction, directional form deliberately declined.** I state no predicted
direction, because the two prediction failures already logged here (D-6, and Stage 1 prediction
#1) both came from applying a plausible argument to the wrong statistic. Instead the prediction
is about **magnitude: all primary effects will be d < 0.8**, so the expected outcome is a bounded
null rather than a positive. `blood_test.py` prints a falsification notice if any primary gene
reaches |rank-biserial| ≥ 0.555 (d ≈ 1.0), so the prediction cannot be quietly dropped.

**Self-test, per the standing rule.** Both scripts were run against a synthetic fixture at
realistic dimensions before handover. `blood_pseudobulk.R` correctly ignored three decoy samples
(two healthy-donor, one TIL) and refused to proceed at any count other than 26 patients;
`blood_test.py` reproduced the frozen 1.28 × 10⁻⁶ minimum p-value, the R0.2 minimum detectable
effect (d = 1.3 at 18 v 8), the falsification notice, and a `*** CONTRADICTS THE
PRE-REGISTRATION ***` flag when the fixture gave B and ASC cells they do not have in real data.

The fixture also exposed a real property worth recording: **CPM is compositional**, so a large
change in one gene shifts the CPM of every other. The scripts normalise on the **full
transcriptome** library size, not the gene panel, which makes this negligible in real data; the
fixture only showed it because its matrix is 3,000 genes wide.

## D-9 — pre-registration §4 misquoted the NK arm sizes (documentation only, no test affected)

**Date:** 2026-12-11. **Direction: none — this changes no result.** Stated first per the rule.

`STAGE2_BLOOD_PREREG.md` §4 said the NK exploratory analysis would fall to "n = 11 v 5". The
run gave **13 v 5**. The script is correct: §3 sets the inclusion rule at **≥ 100 cells**, and
13 HPV− patients meet it. The §4 parenthetical mistakenly quoted the Stage 1 **G0.3** counts
(11/18 and 5/8), which require ≥ 100 cells *and* FcγR detection — a stricter criterion than the
inclusion rule. Two HPV− patients have ≥ 100 NK cells but failed G0.3's detection clause.

No threshold moved and no test changed; the NK result was non-significant at either n. Recorded
because a reader comparing §4 with the output would otherwise suspect the rule had been relaxed
after seeing data. §4's figure is wrong, §3's rule is what ran.

## D-10 — Stage 2 blood arm completed: bounded null, and the bound is the finding

**Date:** 2026-12-11. See `STAGE2_BLOOD_CHECKPOINT.md`.

Nothing significant: `FCGR1A` p = 0.4285, `FCGR2A` 0.7648, `FCGR3A` 0.6049; BH-adjusted all
0.7648. Full 18 v 8 retained, monocytes met the 100-cell rule in 26 of 26 patients.

**The pre-registered magnitude prediction was CONFIRMED** — all primary |d| < 0.8; observed
0.37, 0.15, 0.25. First surviving prediction in this project. Predicting magnitude worked where
two directional predictions failed, because it did not require knowing which way the biology runs.

**The decisive number.** The null is bounded only at **d = 1.3**, while observed effects are
**|d| ≤ 0.37** — so absence is not established, and this analysis had **0.13 power** against
the effect it actually observed. Detecting d = 0.37 at 0.80 power needs **~284 patients** at
this cohort's ratio, or **242** balanced (Noether, verified against the frozen simulated figures
at 18 v 8: 0.42/0.41, 0.56/0.58). This project's five-cohort ceiling of 14 v 46 reaches **0.22**.

**The question is therefore not answerable with existing single-cell HNSCC data** — the cohort
would need to be roughly nine times larger than anything assemblable. That feasibility statement,
together with the Stage 1 anatomical-artefact finding, is what this project actually established.
Both are negative, both are quantified, and the gates are why they were found rather than
written up as effects.

**Not done, deliberately:** the B-cell asymmetry (0/18 HPV− v 4/8 HPV+ reaching 100 cells,
same direction as the GSE182227 tumour observation) was **not tested**. It is a hypothesis
generated by this data and cannot be tested on it.

## D-11 — correction: the existing audit script does NOT read GSE226620 unchanged

**Date:** 2026-12-11. **Direction: this adds a step; it does not change any threshold or result.**

`STAGE0_REENTRY.md` §3 and §6 said GSE226620's per-GSM layout "needs no new code" and that the
existing R audit "reads it unchanged". **That was wrong.** `g02_g03_recoverability_audit.R:90`
resolves the gene file as `sibling(stem, "genes")`, i.e. `*_genes.tsv(.gz)`. GSE226620 ships
`*_features.tsv.gz`. The script would have stopped with "missing genes file for stem".

Caught by reading the script's own matching pattern before handing over a run command, not by
running it — the self-test rule applied to a claim rather than to code.

**Resolution: rename the staged data, do not edit the script.** The Stage 1 counts for both
earlier cohorts came from this exact file; editing it would make the GSE226620 numbers
incomparable with them. A `features` → `genes` copy in the staging directory keeps the audited
script byte-identical. Its line 93 takes symbols from column 2, which is correct for this
series' 3-column `features.tsv.gz` (ENSG, symbol, "Gene Expression").

## D-12 — project re-scoped to a paired within-patient design; HPV demoted to a stratifier

**Date:** 2026-12-11. See `STAGE0_RESCOPE.md`. **Direction: this raises attainable power
roughly two-fold on data already in hand, and it abandons the HPV contrast as primary.**

The Stage 2 null is not evidence that FcγR biology is flat in HNSCC. It is evidence that the
**unpaired between-patient HPV contrast** is the wrong statistic for the cohorts that exist:
d = 1.30 was the smallest detectable effect, and the effects present are |d| ≤ 0.37.

**GSE139324 is a paired cohort and only half of it was used.** Tumour *and* blood come from the
same 26 patients. A Wilcoxon signed-rank test on the within-patient compartment difference
detects **dz = 0.70** at 21 complete myeloid pairs — against d = 1.30 for the contrast that just
returned null. Same patients, same genes, same scripts, no new download.

**What is gained:** grounded directional predictions, which the blood arm conspicuously lacked
(§6 of its pre-registration had to decline one). Tissue macrophages are known FcγRIII-high and
blood monocyte-derived macrophages FcγRIII-low (Bruggeman 2019, PLoS ONE), and TAMs are known
FcγRIIb-bright with HIF/AP-1 driving `FCGR2B` transcription under hypoxia (Hussain 2022, JECCR).
The second also predicts that `FCGR2B` — unmeasurable in blood at 0.041 detection — becomes
measurable in tumour, which would make the activating:inhibitory **balance** framing viable for
the first time in this project.

**What is lost, and it must be stated plainly:** only **4 HPV+ patients** have complete myeloid
pairs. The HPV × compartment interaction has essentially zero power and **is not answerable**.
HPV becomes a declared-underpowered descriptive stratifier. The project's original question is
not rescued by this move; it is replaced by an adjacent one that the data can actually answer.

## D-13 — GSE226620 audited: FAIL, and the cause is a 42-fold batch effect on myeloid recovery

**Date:** 2026-12-12. **Direction: this closes the tumour-only option entirely and strengthens
the Stage 1 finding.** See `STAGE1_CHECKPOINT.md` Part 3.

Download verified at the pre-measured 908,851,200 B, hashed **before** extraction. G0.2 NOT MET
(HPV− 2 of 6, needed 5). G0.3 NOT MET for all four cell types. Verdict `FAIL -> STOP`.

**The informative part.** The 20 titles split 10/10 into `HPV01`–`HPV10` and `P18`–`P32`, and
that split — not HPV — governs myeloid recovery: median 18 versus 785 cells, **42-fold, exact
Mann-Whitney p = 0.00013**, with G0.3 myeloid passing in **2 of 10 versus 10 of 10**. By HPV
status, **p = 0.397**. All 20 samples are oropharyngeal, so anatomy is constant and cannot be
the cause: this is a **third, distinct** mechanism after GSE139324's anatomy and GSE182227's
null-once-anatomy-fixed.

**Cross-cohort conclusion, now the project's best-supported claim:** in three independent HNSCC
cohorts, myeloid recoverability is governed by a technical or anatomical design factor and HPV
status explains none of it.

**Trap recorded: the stated 3′/5′ chemistry split is not recoverable from GEO.** The series
design says 10 samples each, and the batch structure matches that 10/10 exactly — but
`library_strategy`, `library_selection`, `instrument_model`, `extract_protocol_ch1`,
`data_processing` and `description` are **byte-identical across all 20 samples**, with no
per-sample assignment anywhere. So the batch effect is measured; calling it *chemistry* is
inference and is labelled as such. No analysis needing chemistry as a covariate can use this
cohort.

**`STAGE0_REENTRY.md` open item 2 is closed: NOT USABLE.** The pooled tumour contrast (11 v 25,
0.55 power at d = 0.8, 0.22 at measured effects) no longer exists, since the only batch with
recoverable myeloid cells carries 8 HPV+ against 2 HPV−. The re-scoped paired design in
`STAGE0_RESCOPE.md` is unaffected — it uses GSE139324 alone.

## D-14 — magnitude floors added to the Stage 3 pre-registration, before any real paired value

**Date:** 2026-12-12. **Direction: this makes every Stage 3 claim HARDER to support, and makes
prediction P4 strictly harder to satisfy.** Stated first, per the rule.

Found during the fixture self-test of `scripts/paired_test.py`, **on synthetic data only**. No
tumour pseudobulk value and no real paired difference existed when this was written, so the
amendment cannot have been shaped by the result it governs.

**The problem.** The Wilcoxon signed-rank test responds to **consistency of sign, not magnitude**.
On the fixture, `FCGR1A` and `FCGR2A` returned **p = 9.54 × 10⁻⁷** — the floor p-value for n = 21
— on a mean paired difference of **−0.052 log2CPM**, a change under 4%. The cause there was CPM
compositionality (two genes rising steeply in the tumour arm mechanically depress every other
gene's CPM by a small, perfectly consistent amount). The scripts normalise on the full
transcriptome so that specific effect is far smaller in real data, **but the vulnerability is
general**: any systematic technical difference between compartments — sort efficiency,
dissociation, ambient RNA — produces a consistent small shift that signed-rank will flag at the
floor p-value.

**`dz` offered no protection and actively misled.** With between-patient variance of the
difference near zero, `dz` **explodes** instead of shrinking: the fixture reported
`dz = −1041` for that 0.05 log2CPM shift and `dz = +28757` for a 1.43 shift.

**The amendment** (`STAGE3_PAIRED_PREREG.md` §4.1): floors on the raw `log2(CPM+1)` scale —
≥ 1.0 (2-fold) substantive, 0.5–1.0 consistent-but-small with magnitude quoted, **< 0.5 trivial
whatever the p-value and flagged as likely technical**. `dz` is marked unreliable when
\|dz\| > 10. P4 now needs **both** \|dz\| ≥ 0.8 **and** \|mean diff\| ≥ 1.0.

**Why 1.0.** Chosen on principle, not fitted: the literature these predictions rest on describes
FcγRIII as "high" versus "low" between compartments (Bruggeman 2019) — qualitative severalfold
language — and two-fold is the conventional minimum for a substantive expression change. It was
not selected by looking at any observed value.

**Standing lesson:** in a paired design, a p-value alone is not evidence of an effect. Pre-register
a magnitude floor on the measurement scale, because a rank test on consistent sign will reach its
floor p-value on a biologically meaningless shift.

## D-15 — Stage 3 paired analysis: POSITIVE result. P2 (blind) confirmed, P1 falsified

**Date:** 2026-12-12. See `STAGE3_PAIRED_CHECKPOINT.md`. 21 complete pairs, exactly as
pre-registered. No threshold moved.

**`FCGR2B` rises 9.18-fold from blood to tumour myeloid cells in 21 of 21 patients**
(p = 9.54 × 10⁻⁷, the floor p-value for n = 21; detection 0.041 → 0.316). The activating
receptors move far less and in opposite directions: `FCGR2A` +1.80-fold (20/21, p_BH =
1.43 × 10⁻⁵), `FCGR3A` **−1.64-fold** (16/21, p_BH = 0.0152), `FCGR1A` 1.28-fold and both
non-significant and trivial. **The balance shifts toward inhibition.**

**P2 was blind and held.** Predicted from Hussain 2022 (TAMs FcγRIIb-bright; HIF/AP-1 drive
`FCGR2B` under hypoxia) with no prior look at tumour `FCGR2B` in any cohort.

**The balance framing is viable for the first time:** tumour `FCGR2B` detection 0.316 clears the
pre-registered 0.10 floor. Stage 2 could not test it at a blood detection of 0.041.

**P4 held via `FCGR2B` only.** `FCGR3A` failed the amended conjunction (|dz| 0.68, |mean diff|
0.715), so the D-14 amendment — made before the run and designed to be harder — did the job it
was added for.

### P1 FALSIFIED, and it is the same error for the third time

I predicted `FCGR3A` **higher** in tumour (Bruggeman 2019). It is **1.64-fold lower**, in 16 of
21 patients, significant. P1 had been declared *confirmatory, not blind* because the direction
appeared in Stage 1 detection rates — so the prediction I thought was safe is the one that broke.

**Cause: I predicted from DETECTION RATES and tested EXPRESSION.** For `FCGR3A` these move in
opposite directions — detection 0.241 → 0.385 (up) while expression 8.195 → 7.480 (down). More
tumour myeloid cells express it, each contributing less.

**I tested and rejected the obvious technical explanation:** median genes per cell is 1,080 blood
versus 1,152 tumour, a ratio of **1.07**, far too small to yield a 1.64-fold drop. The
dissociation is real, not a complexity artefact. The interpretable reading is a CD16-high
non-classical monocyte subset dominating the blood pseudobulk mean — which also exposes that
**pseudobulk cannot separate "few cells expressing highly" from "many expressing weakly"**.

This is the third occurrence of predicting from one statistic and testing another (D-6; Stage 1
prediction #1). Recorded narrowly: **detection breadth and expression level are not
interchangeable, and a prediction must name the statistic it will be judged on.**

**Deliberately not done:** no per-cell or subset analysis of `FCGR3A` (a new hypothesis needing
its own pre-registration), no HPV claim from the 4 HPV+ pairs — not even HPV-independence — and
no functional claim, since transcript is not protein and no phagocytosis assay was done.

## D-16 — Stage 4 per-cell follow-up pre-registered, and labelled EXPLORATORY

**Date:** 2026-12-12. **Direction: this adds no claim and can only weaken or qualify the
interpretation of a Stage 3 result; the Stage 3 result itself is untouched whatever the outcome.**

`STAGE4_PERCELL_PREREG.md` frozen before any per-cell value was computed. It asks whether blood's
higher `FCGR3A` pseudobulk level comes from a minority of very high-expressing cells or from a
broad shift.

**It is explicitly exploratory and says so in its first section.** The hypothesis was generated by
the Stage 3 data and **no independent dataset can test it** — GSE182227 and GSE226620 have no
blood, so no paired compartment comparison exists elsewhere. Nothing in Stage 4 may be reported as
confirmatory and no successful prediction may be claimed from it. What it *can* do is **falsify**
the proposed mechanism, and the interpretation table (§7) gives the subset explanation a route to
rejection.

**A confound was found and designed out before freezing.** The obvious statistic — share of a
patient's `FCGR3A` counts in the top decile of cells — is **confounded with detection rate**, and
the compartments differ there (blood 0.241, tumour 0.385). Fewer expressing cells concentrate
counts by arithmetic alone, so blood would look subset-driven even with identical shapes. Every
concentration statistic is therefore computed **among expressing cells only**, with a
pre-registered floor of ≥ 30 expressors per patient per compartment. That floor may reduce the
pair count below Stage 3's 21, which is a different inclusion rule and **not** a discrepancy to
reconcile.

**A circularity was found and designed out.** `CD14` is part of the frozen classifier
(`mono_any = CD68 OR CD14`), so myeloid cells were partly selected on it. It is excluded from the
primary marker set; `MS4A7`, `CDKN1C`, `LST1`, `TCF7L2`, `FCN1`, `S100A8`, `S100A9` are all clean.

**Self-test acceptance criterion is stated up front:** two fixtures, one with a planted
high-expressing subset and one with a uniform shift. The machinery must call them differently, or
it is not a test of anything.

## D-17 — Stage 4 S2 was mis-specified and could not detect the mechanism it tested

**Date:** 2026-12-12. **Direction, stated plainly: this makes the subset mechanism EASIER to
support, because the frozen S2 was biased toward rejecting it.** That is the opposite direction
from D-14 and warrants more suspicion, not less. Found on synthetic fixtures; **no real per-cell
value had been computed.**

**The flaw.** `STAGE4_PERCELL_PREREG.md` §4 froze S2 as "drop the top **decile** of expressing
cells and see whether the compartment difference halves". A 10% trim can only detect a subset that
is **at most 10% of expressing cells**. The hypothesised population defeats this: non-classical
monocytes are roughly 10% of blood monocytes but are most of the `FCGR3A`-positive ones, so as a
share of **expressors** they could be 30–40%. At blood detection of 0.241, a 10% trim would leave
most of such a subset in place and S2 would report "broad" whatever the truth.

**Caught by the §10 acceptance criterion, which is why it was written.** A fixture with a subset
planted by construction (10% of myeloid cells ≈ 30% of expressors) returned ratio **0.873** and
**rejected a mechanism that was true by construction**.

**The amendment.** The trim is scanned across **f = 0.05, 0.10, 0.20, 0.30, 0.40, 0.50, 0.60** of
expressors and the bounds are applied to the **minimum** ratio. **The numeric bounds 0.5 and 0.8
are unchanged from the frozen version** — only the trim range moved — and §7 still requires S1 and
S2 to agree. S1 conditions on expressors and cannot be moved by the trim range, so it remains an
independent check. The **full curve is reported**, because the shape is the evidence: a minority
subset makes it fall steeply once f passes the subset's share, while a broad shift leaves it flat,
since trimming both compartments alike barely changes their difference.

**After the fix, on the same fixtures:** the subset curve collapses to ratio **0.194 at f = 0.30**
— precisely the planted subset's share of expressors — while the broad curve stays at **0.99–1.02
at every f**. Verdicts: `CONSISTENT WITH the subset mechanism` and `Subset mechanism REJECTED`
respectively. **Acceptance criterion met.**

### Two further corrections in the same pass

**S1 mis-classified a negative result as equivocal.** The subset mechanism predicts blood *more*
concentrated. The broad fixture gave a Gini difference of **−0.024** — tumour slightly more
concentrated — which **contradicts** the prediction, yet the code called it "equivocal" because it
tested `abs(m1) < 0.02`. Corrected to `m1 < 0.02`, so near-zero and negative differences both
count against the subset mechanism, and only a difference in the predicted direction below the
substantive floor is equivocal. This implements §4 as written rather than amending it; thresholds
unchanged.

**A sign flip is now reported explicitly.** In the subset fixture `D_trim` changes sign (−3.34 to
+0.68): the removed cells were not merely contributing to the compartment difference, they were
**reversing** it. The script now says so when it happens, because "the ratio is small" understates
what that means.

## D-18 — Stage 4 result INDETERMINATE; and S2's "broad" criterion was mis-calibrated by me

**Date:** 2026-12-12. See `STAGE4_PERCELL_CHECKPOINT.md`. 20 of 26 patients included under the
pre-registered expressor floor (Stage 3's 21 minus HNSCC_5, which clears the myeloid floor but
not the new one — the different rule §3 anticipated, not a discrepancy).

**Result by the frozen table: `INDETERMINATE`. S1 null, S2 "subset".** The verdict stands as
frozen and is not reclassified.

- **S1: no concentration difference.** Gini among expressors, blood 0.481 versus tumour 0.461,
  difference **+0.020**, p = 0.3884, blood higher in only 11 of 20 patients. Trivial by magnitude.
- **S3: decisive, and it is the part that held.** The top decile of `FCGR3A` expressors in blood
  carries a non-classical monocyte signature — `MS4A7` +0.825, `LST1` +0.683, `CDKN1C` +0.486,
  `TCF7L2` +0.390, `S100A8` −1.057, `S100A9` −0.842, all p(BH) = 2.23 × 10⁻⁶. Six of seven markers
  as predicted. **`FCN1` is the exception** (−0.053, p = 0.4749) and is reported, not smoothed
  over. `CD14` was excluded as circular, so none of this rests on a selection artefact.

### The methodological error, which is the substantive content of this entry

**I justified S2's ≥ 0.8 "broad" bound with reasoning lifted from my own fixture, and it does not
generalise.** The pre-registration asserted that a broad shift gives a nearly flat trim curve
"because trimming both compartments alike leaves their difference almost unchanged". **The broad
fixture was flat only because I built both compartments with identical distributions.** Real
compartments differ in shape, so the curve declines under trimming **even with no discrete subset**.

**S2 therefore scores "subset" for any graded difference, and its verdict here carries little
weight.** The real curve declines **monotonically** (slopes −0.60, −0.92, −1.30, −1.37, −1.99,
−1.53) with **no elbow and no rebound**, reaching its minimum at the edge of the scan. The subset
fixture, by contrast, plateaus then falls off a cliff at f = 0.30 — the planted subset's share of
expressors — then **rebounds** (+1.87). The elbow and rebound are the signature of removing a
discrete population, and the real data has neither.

**Reading, with S1 and the shape rather than S2:** the high-`FCGR3A` blood cells **are**
non-classical monocytes (S3), but `FCGR3A` expression across blood myeloid cells is a **continuum,
not two populations**, so there is no threshold at which removing "the subset" removes the
difference. The §2 wording of `STAGE3_PAIRED_CHECKPOINT.md` — that a subset "dominates the
pseudobulk mean" — is **too strong** and is corrected by this entry.

**Standing lesson:** a fixture validates the *machinery*, never the *criterion*. A threshold whose
justification rests on how the fixture was constructed is calibrated on an artefact. Where a
criterion depends on distributional shape, pre-register the shape statistic itself — here, elbow
and rebound detection — not a bound on a single summary.

**The Stage 3 result is untouched:** `FCGR3A` 1.64-fold lower in tumour, p(BH) = 0.0152 (§7).

## D-19 — replication target found and assessed: GSE309368, MARGINAL (probably not evaluable)

**Date:** 2026-12-12. See `STAGE5_REPLICATION_SEARCH.md`. **Direction: this does not change any
existing result; it bounds what a replication can deliver.**

**Found:** `GSE309368` (*Science Immunology*, PMID 41385607, public Sep 2025, NIH NCT03429036) —
**8 oral cavity SCC patients with paired fresh blood and tumour**, treatment-naive, tumour sorted
**CD45+** exactly as GSE139324, blood in a low-density PBMC-equivalent fraction, ~230 MB for the
16 samples needed. Format verified by opening a file: 36,601 features, **all Gene Expression**,
GRCh38, and **every gene this project needs present including `FCGR2B`**. Oral cavity SCC is
predominantly HPV−, so a clean replication there would show the shift is not HPV-driven without
needing an HPV contrast — something Stage 3's 4 HPV+ pairs could not do.

**Power is not the constraint.** At the observed dz = 3.48, six pairs give power 1.00. But **at
five pairs the smallest attainable two-sided p is 0.0625**, so significance is unreachable:
**six evaluable pairs is a hard floor** and is pre-registered as a stopping condition.

**Two measured problems.**

1. **The matrices are not cell-called despite being named `filtered_feature_bc_matrix.h5`.** All
   five files inspected have **exactly 10,000 barcodes** — a fixed cap — and depth varies about
   **4,000-fold**, median genes per cell running from **1 to 3,904**. The 200-gene floor does the
   cell calling, leaving 387 to 9,992 usable cells.
2. **Applied to this cohort the frozen classifier measures depth, not myeloid content.** On a
   5-of-24 preview (explicitly not the pre-registered audit, and not a cohort proportion),
   **two of three tumours yielded two myeloid cells** (OCSCC5: 2 of 387; OCSCC6: 2 of 578), while
   OCSCC7 gave 301 of 5,678. Decisively: both blood samples are **CD11b+ sorted** and so should
   both be overwhelmingly myeloid, yet one scores **13.9%** and the other **74.5%** — the frozen
   rule requires **co-detection of two or three transcripts**, which cannot happen at a median of
   1–7 genes per cell.

**Third variant of one pattern.** GSE139324 fails on **anatomy**, GSE226620 on **batch**,
GSE309368 would fail on **depth**. In all three, a technical property of the data governs myeloid
recoverability. That strengthens the §11.5 cross-cohort claim rather than weakening it.

**The classifier must not be relaxed to rescue the replication.** Loosening it breaks
comparability with the Stage 1 counts and Stage 3 pairs, and a replication run with different cell
definitions is not a replication.

**Recorded so it cannot later be misused:** in OCSCC7, the one patient with adequate cells in both
compartments, `FCGR2B` detection is 0.458 in tumour against 0.206 in blood — the same direction as
Stage 3. **This is n = 1, proves only that the code path runs, and is not a partial replication.**

**Also recorded:** I inferred a supplementary filename from a sample title and got a 404 — the
title says "OCSCC patient 5, tumor" while the file is `GSM9266348_HNSCC5_T_...`. Supplementary
filenames come from metadata, never from titles.

## D-20 — Stage 5 replication gate pre-registered; HDF5 converter written; audited guard parameterised

**Date:** 2026-12-12. `STAGE5_REPLICATION_PREREG.md` frozen before GSE309368 was downloaded
beyond the 5 files inspected for format. **This is the project's first genuinely confirmatory
test** — independent data, independent patients, direction fixed in advance by Stage 3.

**The gate, pre-registered before download: ≥ 6 of 8 patients must reach ≥ 100 myeloid cells in
BOTH compartments** under the **unchanged** classifier and 200-gene floor. Below 6 the result is
`NOT EVALUABLE`, never "failed replication", because at n = 5 the smallest attainable two-sided p
is 0.0625. The §4.2 preview measured 2 myeloid cells in each of two tumours, so **the gate is
expected to be tight and may fail** — recorded in advance so that failure is an outcome rather
than something to argue around.

**`scripts/h5_to_mtx.py`** converts the 10x `.h5` files to MatrixMarket triplets named to the
GSE139324 convention, so the audited pipeline needs no new format code (the D-11 lesson: convert
the data, not the script). It asserts a single top-level group, `feature_type` of exactly
`{Gene Expression}`, all 20 required genes present, and consistent shape/indptr; it records each
source's sha256 in a manifest. A sample is excluded simply by leaving it out of the map file,
which is how the granulocyte fraction and the healthy donors are dropped.

**Self-tested with an independent round trip** on three real files: dimensions, nnz, **total UMI
sum**, gene count and barcode count all reproduced from the HDF5 by a separate reader —
36601 × 10000 with sums 671,127 / 613,934 / 2,378,462, all MATCH. A missing input and a bad
compartment label each exit 1.

**One change to an audited script, deliberately minimal.** `paired_pseudobulk.R` hard-coded 52
samples / 26 patients. The expected patient count is now an optional 5th argument **defaulting to
26**, so GSE139324 behaviour is byte-identical, and GSE309368 passes 8. **Only the guard is
parameterised; the classification block is untouched** (verified: `MK` list intact).

## D-21 — Stage 5 replication: NOT EVALUABLE. Gate failed at 4 of 8 pairs

**Date:** 2026-12-13. **Direction: this leaves the Stage 3 result unreplicated; it does not
weaken or strengthen it.** See `STAGE5_REPLICATION_CHECKPOINT.md`.

Gate required ≥ 6 pairs; **measured 4**. At n = 4 the smallest attainable two-sided p is 0.125, so
`paired_test.py` was **not run** — the test could not have returned significance on any data.
NK, B and ASC gave 0 complete pairs.

**The cause was predicted before download** (`STAGE5_REPLICATION_SEARCH.md` §4, from a 5-sample
preview): matrices not cell-called, 10,000-barcode cap, ~4,000-fold depth range, and a frozen
classifier that needs co-detection of 2–3 transcripts and therefore measures depth. **The
prediction held.**

Conversion itself was clean: 16 samples, 220 MB, all assertions passed, source sha256 in
`CONVERSION_MANIFEST.tsv`. The pipeline worked; the data could not support the design.

**Not done, deliberately:** classifier not relaxed, 200-gene floor not lowered, 6-pair floor not
renegotiated, no claim from the 4 pairs or from the n = 1 observation.

**Consequence:** the Stage 3 `FCGR2B` finding is **unreplicated** and must be stated as one-cohort
evidence. The HPV-independence claim remains unavailable.

**Fourth cohort, fourth technical cause** — anatomy, nothing-once-anatomy-fixed, batch, depth —
and HPV explains recoverability in none of them. `STAGE1_CHECKPOINT.md` §11.5 is now supported in
four independent datasets and is the project's most robust claim.

**Two of my own errors in this stage, both costing a round trip:** I guessed a supplementary
filename from a sample title (404; filenames come from metadata — D-19), and I ran the converter
with `python3 -I`, which suppresses user site-packages and so hid the h5py that had just installed
there. `-I` is right for untrusted data directories but wrong when a dependency lives in
`~/.local`.

## D-22 — Stage 6 pre-registered: N-glycan processing, EXPLORATORY and non-blind

**Date:** 2026-12-13. **Direction: adds no claim; the expected outcome is trivial or small, and
that expectation is recorded in the pre-registration itself.** See `STAGE6_GLYCO_PREREG.md`.

Reinstates the glycosylation objective dropped at Gate 0, **but not as IgG Fc glycosylation.** Fc
glycans are made by plasma cells, which failed every gate (0 of 26 in blood, 1 of 26 in tumour),
and glycan structures need mass spectrometry. What is testable is **N-glycan processing capacity of
the myeloid compartment** in the same 21 pairs as the Stage 3 result. The link to the main finding
is real rather than decorative: FcγRs are N-glycoproteins and FcγRIIIa glycosylation modulates IgG
affinity.

**Three of eight genes clear a 0.10 detection floor in both compartments** — `MGAT1` (0.350/0.553),
`B4GALT1` (0.211/0.312), `MAN2A1` (0.108/0.138). The other five, `FUT8` among them, are **not
evaluable and must never be reported as null**. `FUT8` matters most for IgG effector function and
is excluded; that has to be stated wherever this is reported.

**Non-blind, and §0 says so.** The mean paired differences were visible while screening detection
rates (`MGAT1` +0.354, `B4GALT1` −0.162, `MAN2A1` −0.650), so no §4 direction can count as a
successful prediction. **All three sit below the substantive 1.0 floor and two below the 0.5
trivial floor**, so the pre-registration records in advance that the likely outcome is trivial.

**Also recorded:** the project title claims IgG Fc glycosylation and should not. Suggested
replacement in §9.

## D-23 — Stage 6 result: no coherent glyco shift; MAN2A1 is the one signal

**Date:** 2026-12-13. See `STAGE6_GLYCO_CHECKPOINT.md`. 21 pairs, thresholds unmoved.

`MAN2A1` **−0.650 log2 (1.57-fold down) in 20 of 21 patients**, p(BH) = 2.0 × 10⁻⁵, "consistent
but small". `MGAT1` +0.354 significant but **trivial** by the D-14 floor. `B4GALT1` −0.162,
not significant. All three moved in the §4 directions, but those were **non-blind** (§0), so no
prediction credit. §6 required all three significant and ≥ 0.5 for a coherent shift; **not
reached.**

**The pre-registration predicted this.** §5 recorded in advance that all three differences sat
below the substantive floor and that *trivial* was the likely verdict. Two of three were trivial.

`FUT8`, `ST6GAL1`, `MGAT2`, `MAN2A2`, `MGAT3` not evaluable (detection < 0.10). **`FUT8` is the
strongest determinant of FcγRIIIa-mediated killing and cannot be tested here** — stated wherever
this is reported.

**Standing consequence: the project title's IgG Fc glycosylation claim is not supported and must
be dropped.** Fc glycans come from plasma cells, which failed every gate, and need mass
spectrometry. What is supported is one glycan-processing enzyme lower in tumour myeloid cells.

## D-24 — Stage 7 pre-registered: ASC glycosylation machinery, DESCRIPTIVE ONLY

**Date:** 2026-12-14. See `STAGE7_ASC_PREREG.md`. **Direction: adds measurement, no inference.**

GSE149327 (Wieland *Nature* 2021, PMID 33208941): 15 **bulk** RNA-seq libraries of sorted B-cell
populations from HPV+ HNSCC — ASC, GC and activated B cells from 2 tumours and 2 metastatic lymph
nodes, plus single influenza-PBMC and naive samples. Per-sample `counts.txt.gz` from
featureCounts, **Ensembl-keyed** (a symbol lookup returns nothing; IDs resolved via Ensembl REST).

**Why it is worth adding:** bulk sequencing of sorted plasma cells removes the single-cell dropout
that floored Stage 6. In GSM4497820 (tumour ASC, 20.5M library) `FUT8` has **1,176 counts** and
`ST6GAL1` **10,662**, against scRNA-seq detection of 0.028 and 0.053 where both were declared not
evaluable. `MGAT3`, at 0.000 detection in Stage 6, is measurable at 9 counts. Identity is
unambiguous: `XBP1` 42,339, `MZB1` 42,413, `PRDM1` 11,992, `SDC1` 7,919.

**Why it runs no test: 4 sites per cell state.** At n = 4 the smallest attainable two-sided
signed-rank p is **0.125**, so no arrangement of this data can reach significance. **No p-value
will be computed.** The stage reports per-sample values with every individual point shown.

**Four pre-registered directional expectations** (§2), including a stop condition: if the identity
controls do not separate ASC from GC and activated, the sort is reported as unverified and nothing
else is interpreted.

**The two-sided framework is explicitly conceptual** (§4): different patients, cohorts and assays,
so no ligand-receptor or cross-cohort inference. And **enzyme transcript is still not glycan** —
flagged in §3 as the limitation most likely to be elided once the numbers look clean.

## D-25 — Stage 7: sort gate failed on a badly chosen threshold; expectation 1 falsified

**Date:** 2026-12-14. See `STAGE7_ASC_CHECKPOINT.md`. **Direction: the threshold error, if
corrected, would LICENSE interpretation — so it gets more scrutiny, and the frozen verdict stands.**

**Gate failed.** §2 required all four ASC identity controls above 100 CPM. `SDC1` returned
**85 and 86 CPM** in two of five ASC samples. Verdict: **UNVERIFIED**, not overridden.

**My threshold was the problem.** `SDC1`/CD138 is a surface marker routinely low and variable at
transcript level; a flat 100 CPM floor was a poor choice for it. The other three controls are
unambiguous in all five samples (`XBP1` 2,060–5,146, `MZB1` 2,064–3,650, `PRDM1` 361–736). The
cells are plasma cells. A future version should drop `SDC1` from the gate or give it its own floor,
decided before looking.

**Expectation 1 FALSIFIED, independently of the gate.** I predicted ASCs would carry *higher*
glycosylation machinery than GC and activated B cells. **Nine of thirteen genes run the opposite
way.** `ST6GAL1` 519 vs 1,430 (GC), `MGAT5` 2.8 vs 27/58, `B4GALT1` 41 vs 74/136, `MGAT4A` 11 vs
49/54, `MAN2A1/2` and `MGAT3` all lowest in ASC.

**The pattern is coherent.** `MGAT1`, which initiates complex N-glycan processing, is **highest**
in ASCs (257 vs 188/166), as are `B4GALT2` and the GDP-fucose transporter `SLC35C1`, while nearly
every downstream elaborating enzyme is lowest. ASCs look configured to begin glycan processing and
not complete it — a better finding than the one predicted, and arrived at by being wrong.

**Outlier recorded:** `ST6GAL1` in LN1 is 44,301 counts against 9,623–13,083 elsewhere. Sialylation
summaries here are sensitive to that single sample.

**Stage 7's premise held:** `FUT8` 734–2,150 and `ST6GAL1` 9,623–44,301 counts in every ASC, where
Stage 6 had 0.028 and 0.053 detection and declared both not evaluable.

## D-26 — transcript–glycan evidence matrix; two Stage 7 genes demoted

**Date:** 2026-12-14. See `GLYCAN_EVIDENCE_MATRIX.md`. **Direction: this REMOVES genes from
interpretation; it adds none.**

Sixteen genes assessed on biochemical function, the Fc glycan feature they can affect, whether the
link is established, measured ASC expression (Stage 7) and measured evaluability (Stage 6 detection
rates).

**It immediately demotes two genes this project already reported.** `MGAT4A` and `MGAT5` build
tri- and tetra-antennary structures, while **IgG Fc glycans are overwhelmingly biantennary**, so
their striking variation across B-cell states in Stage 7 (`MGAT5` 2.8 vs 58 CPM) says little about
Fc. `MGAT3` is mechanistically important but too low to interpret (4.8 CPM; 0.000 single-cell
detection). `IKZF1`, `RUNX1` and `RUNX3` were nominated by association studies and have no
enzymatic step, so they cannot carry a glycan claim at all.

**Genes that can bear weight:** `FUT8`, `B4GALT1`, `ST6GAL1`, `MGAT1`, `MAN2A1`, `SLC35C1`,
`SLC35A2`.

**Column D — whether a human study measured both expression and IgG glycans — is left unfilled
deliberately.** Filling it from memory would put unverifiable citations in a document whose purpose
is to prevent unsupported claims.

**GSE270270 verified as the one real bridge candidate** (PMID 42667654, B-cell RNA-seq, 12
subjects: 4 lean / 4 obese / 4 obese+T2D, with IgG galactosylation and sialylation measured in the
same subjects). **Individual glycan values are NOT in GEO** — expression matrices only, so they
must come from the paper's supplement. The cohort is obesity, not cancer. The "Wiggins study" was
named without an identifier and **has not been located or verified**; nothing relies on it.

## D-27 — matrix table repaired; WNT3 assessed and declined as a priority

**Date:** 2026-12-14. Six matrix rows were missing their column D cell, misaligning the
human-study and expression columns (`MGAT2`, `MAN2A2`, `MGAT4A`, `MGAT5`, `B4GALT2`, `SLC35A2`,
plus the three transcription factors). All rows now carry seven cells. README updated to reference
the matrix and the narrower interpretation.

**`WNT3` was proposed as the next priority "alongside the experimentally supported galactosylation
pathway". Checked, and that pairing does not hold.** `WNT3` encodes a Wnt ligand with no
glycosyltransferase activity and no step in N-glycan biosynthesis. PubMed `WNT3`+IgG returns **2
records**, only one of which (PMID 42667654, the GSE270270 obesity paper) concerns IgG glycans;
the control `B4GALT1`+IgG+galactosylation returns 9. It is added to the matrix as a **single-study
association lead**, explicitly not as experimentally supported, and it is absent from both measured
panels.

**Recommended priority instead: `B4GALT1` and `ST6GAL1`** — established enzymology, measured in our
ASCs, and the two traits GSE270270 actually quantifies, making them the only genes where our data
and that study are comparable at all.

The unverified "Wiggins" reference remains unverified and unused; agreed it must not enter a
manuscript without exact publication details.

## D-28 — Stage 8: WNT3–B4GALT1 check is UNINFORMATIVE; positive control failed

**Date:** 2026-12-14. See `STAGE8_WNT3_CHECKPOINT.md`. **Direction: establishes nothing in either
direction.**

H1 `WNT3` vs `B4GALT1`: rho = −0.280, p = 0.376. **But H2, the positive control, also failed** —
`B4GALT1` vs `ST6GAL1`, two established IgG-glycan enzymes acting in sequence, gave **rho = −0.063,
p = 0.850**. A design that cannot recover that correlation cannot exclude the one it was built to
test, so **H1's null is uninterpretable rather than negative.**

Causes: n = 12, narrow dynamic range (`B4GALT1` 205–459 CPM, `ST6GAL1` 395–601), and `WNT3` barely
expressed at median **5.31 CPM** (min 0.99), where rank correlation is noise-driven.

**The transcript–glycan arm was never tested** — IgG galactosylation values are not in GEO and
require the supplement of PMID 42667654.

**Defect recorded:** the printed group tally read `Lean 4, Obese_T2D 8` because `"T2D" in filename`
also matches `Obese_non_T2D`. Group labels are not used in any correlation, so no result changes,
but the substring test should have been anchored.

**Recommendation: drop `WNT3`.** Prioritise `B4GALT1` and `ST6GAL1`.

## D-29 — corrections to Stages 7 and 8, the evidence matrix and the README

**Date:** 2026-12-14. **Direction: every change below weakens or narrows a claim.**

**Stage 8 relabelled `INCONCLUSIVE` and EXPLORATORY.** No separate dated pre-registration exists
for it, so the script-header predictions carry no pre-registration status.

**Two controls withdrawn as mislabelled.** H2 (`B4GALT1` vs `ST6GAL1`) was called an obligatory
positive control; **sequential enzymology does not predict correlated transcript abundance**, so
its rho = −0.063 is not evidence the design is broken. H3 (`WNT3` vs `MZB1`) called `MZB1`
unrelated; `MZB1` has an established role in antibody secretion and ER folding and is a poor
negative control. The earlier "the design cannot resolve co-expression" framing is withdrawn.

**What stands: H1 is inconclusive and is not biological absence.** rho = −0.280 at n = 12.

**The pooled correlation was the wrong statistic.** 4 lean / 4 obese / 4 obese+T2D; a pooled rho
can reflect between-group differences rather than within-individual relationships. A corrected
version needs per-group values, individual points shown, group adjustment, and TMM/logCPM or
DESeq2/VST rather than plain CPM.

**The WNT3 hypothesis was too narrow.** The published work shows `WNT3` overexpression reduces IgG
galactosylation and sialylation, but **not consistently via `B4GALT1`** (modest decrease in
HEK293FS, no change in ARH-77), pointing to non-canonical mechanisms. `WNT3` is withdrawn **only
from the `B4GALT1` co-expression marker role**, not from the biological hypothesis.

**Correction to D-26:** the glycan data are **not in the supplement**. The data-availability
statement directs requests to the **corresponding author**. 11 derived glycan traits; qPCR covered
more participants than RNA-seq, and matching must be asked about, not assumed.

**Stage 7's "nine of thirteen" is qualified.** It includes `MGAT4A`, `MGAT5` and `MGAT3`, which the
matrix demotes or marks uninterpretable, so it may not be read as a coordinated reduction in Fc
glycosylation machinery. On the Fc-relevant panel the contrast is weaker: `B4GALT1`, `ST6GAL1`,
`MAN2A1` lower in ASCs; `MGAT1`, `SLC35C1` higher; `FUT8`, `SLC35A2` flat.

**Stage 7 identity limitation preserved**, not retrospectively amended: README now says "samples
annotated as plasma cells" with the failed `SDC1` gate stated.

**README wording narrowed throughout** to separate transcript abundance from protein abundance,
glycan composition and FcγR function. Deviation count corrected from 21 to 28; Stage 8 and the
evidence matrix added to the file list; the "every stage has a frozen pre-registration" claim
corrected.

**GSE270270 is an obesity cohort** and cannot validate an HPV-specific mechanism.

## D-30 — Stage 9: the FCGR2B increase is not explained by composition

**Date:** 2026-12-14. See `STAGE9_COMPOSITION_CHECKPOINT.md`. **Direction: this strengthens the
Stage 3 result, which is a reason for more scrutiny of the method, not less.**

**Within a single marker-matched stratum, `FCGR2B` is 6.46-fold higher in tumour than blood in
21 of 21 patients** (mean diff +2.691 log2, dz = +2.58, p = 9.54 × 10⁻⁷, substantive by D-14).
The compositional explanation — that Stage 3 merely restated tumours containing macrophages — does
not hold. **The fall from 9.18 to 6.46 indicates composition contributes about a third of the
original fold change and not the rest.**

**The stratification only half-worked, and that is recorded rather than glossed.** **No patient had
≥ 30 macrophage-like cells in both compartments; that stratum is empty.** The likely cause is my
scoring rule: `S100A8` and `S100A9` are among the most abundant myeloid transcripts, so a mean-CP10K
score over `FCN1`/`S100A8`/`S100A9`/`SELL`/`VCAN` nearly always exceeds one over
`C1QA`/`C1QB`/`APOE`/`TREM2`/`MRC1`. The rule compares absolute magnitudes rather than relative
enrichment and is biased to the monocyte set by construction. A corrected version would z-score each
set across cells or assign by rank. **Not changed retrospectively.**

So the planned two-stratum comparison did not run; what ran was a within-dominant-stratum
comparison. It still answers the compositional question, since the compared cells are matched on ten
markers, but **nothing here covers macrophage-like cells.**

**No monocyte-versus-macrophage identity claim is made** (D-1 stands).

## D-31 — Stage 9b: both strata evaluable; composition does not explain the FCGR2B increase

**Date:** 2026-12-14. See `STAGE9_COMPOSITION_CHECKPOINT.md` (Stage 9b section). **Direction: this
strengthens the central result, so the method was corrected before the result was accepted, not
after.**

Marker scores z-scored across cells before stratum assignment, fixing the bias the Stage 9
checkpoint had already identified (raw means favoured the monocyte set because `S100A8`/`S100A9`
dominate it). Stage 9 is retained unchanged as the first analysis.

**Both pre-registered strata are now evaluable at 21 patients each, and `FCGR2B` is higher in
tumour in 21 of 21 patients in both:** monocyte-like +3.561 log2 (11.80-fold, dz = +3.07),
macrophage-like +2.842 log2 (7.17-fold, dz = +3.11), both p = 9.54 × 10⁻⁷ and substantive by D-14.
No unassigned cells.

Per §4 of the pre-registration this is the outcome under which the compositional explanation fails:
the increase is present **within each marker-defined population separately**, so it cannot arise
from a shift in their proportions.

**Limits retained:** z-scoring partitions by relative enrichment and does not establish that two
discrete populations exist, so this concerns **composition as an explanation**, not cell identity
(D-1 stands). **No compositional fraction is claimed** — the stratified fold changes are computed on
different subsets from the unstratified 9.18 and are not a decomposition. Transcript only; one
cohort; unreplicated. `FCGR2B` in HNSCC tumour myeloid cells is already described in the literature;
the contribution is the paired within-patient quantification.

## D-32 — Stage 9c: common-reference states; composition is not the explanation

**Date:** 2026-12-14. **Direction: strengthens the central result, so the method was corrected
first.** See `STAGE9_COMPOSITION_CHECKPOINT.md` (Stage 9c).

Stage 9b's weakness: marker scores were z-scored **within each sample**, so strata were not on a
common scale across the compartments being compared. Stage 9c pools all 52 samples' myeloid cells,
derives one reference per score (`mac` 0.3395 ± 0.7501, `mono` 2.1876 ± 1.2552), and assigns states
against it, giving **jointly defined, directly comparable cell states**.

**`FCGR2B` is higher in tumour within both shared states:** monocyte-like +2.110 log2 (4.32-fold,
dz = +1.27, p = 2.0 × 10⁻⁴, 19/20) and macrophage-like +2.881 log2 (7.36-fold, dz = +2.97,
p = 1.9 × 10⁻⁶, **20/20**). Both substantive by D-14. 20 patients per state.

**The compositional shift is confirmed and is not the explanation.** State proportions do differ by
compartment — monocyte-like 383 cells in blood vs 98 in tumour, macrophage-like 130 vs 238 — yet
`FCGR2B` rises inside each state separately. **A proportion shift cannot produce an increase present
within both groups.** The effect is larger in macrophage-like cells, so the states are not
equivalent.

**Limits retained:** relative-enrichment assignment does not establish discrete populations, so this
is about composition as an explanation, not cell identity (D-1). **No compositional fraction
claimed** — 9.18, 4.32 and 7.36 come from different subsets. Transcript only; one cohort;
unreplicated. Prior literature already reports `FCGR2B` in HNSCC tumour myeloid cells.

## D-33 — Stage 9c verdict narrowed; residual cell-state confounding recorded

**Date:** 2026-12-14. **Direction: weakens the claim.**

"Definitive version of the control" and `NOT EXPLAINED BY COMPOSITION` overstated it. The verdict is
now **`NOT EXPLAINED BY COARSE COMPOSITION`** — the strictest control this dataset allows, not proof
that composition is eliminated.

Three limits recorded explicitly in the checkpoint, the second newly:

1. Marker-defined **partitions, not validated identities**. Two comparable analytical groups, not two
   demonstrated biological populations (D-1).
2. **Finer cell-state differences are not excluded.** Within either group, tumour and blood cells may
   differ in activation, differentiation or inflammatory state, any of which could drive `FCGR2B`.
   **This is now the strongest remaining alternative explanation**; addressing it needs joint
   clustering or reference mapping, not a two-way marker partition.
3. **Unreplicated.** GSE309368 missed the pre-registered gate (4 pairs vs a floor of 6), so
   replication **was not possible** rather than failed. Single-cohort finding.

Novelty position unchanged: `FCGR2B` in HNSCC tumour myeloid cells is already described. The
contribution is the paired within-patient quantification and its persistence within shared
marker-defined states.

## D-34 — Stage 9c departs from its pre-registration on unassigned cells

**Date:** 2026-12-14. **Direction: neutral to the result; it widens what is not controlled.**

**§3 of `STAGE9_COMPOSITION_PREREG.md` requires cells scoring zero on both marker sets to be reported
as unassigned. Stage 9c does not do this.** It assigns every cell with
`ifelse(zm > zo, "mac_like", "mono_like")` and hard-sets `n_unassigned <- 0L`.

Rationale: against a **common reference** a score of zero is not neutral but a position relative to
the pooled mean, so "zero on both sets" loses meaning, and standardised scores give every cell a
side. **Consequence: cells expressing neither marker set are forced into a stratum**, where Stages 9
and 9b would have set them aside, and the reported unassigned count of 0 reflects the code rather
than the data. Recorded rather than reconciled quietly, since a reviewer comparing script to
pre-registration would otherwise flag an undocumented departure.

**Sensitivity analysis not performed:** the reference pools all cells, so samples contributing more
cells weight it more. A **patient-balanced reference** would test whether the state boundary shifts.
Not run; the Stage 9c result should be read with that open.
