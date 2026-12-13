# HPV-associated Fcγ receptor landscape in head and neck squamous cell carcinoma

A cell-type-resolved analysis of activating and inhibitory Fcγ receptor expression in
HPV-associated and HPV-independent HNSCC, using paired tumour and peripheral blood single-cell
transcriptomes, with a bounded sub-analysis of core-fucosylation machinery in antibody-secreting
cells.

## Status

Stage 0 complete: `GO-WITH-CHANGES` (2026-12-10). See [STAGE0.md](STAGE0.md). All 29 fact rows
resolved; G0.4 failed and its pre-registered consequence has been applied.

Stage 1 is **complete** — both cohorts audited, 2026-12-10 and 2026-12-11.
**Verdict: `FAIL` → `STOP` on both** ([STAGE1_CHECKPOINT.md](STAGE1_CHECKPOINT.md); Part 1 is
GSE139324, §10 is GSE182227). In neither cohort does any cell type have enough cells in enough
patients in *both* HPV arms.

**The substantive result is a confound, confirmed twice.** In GSE139324, where every HPV+ tumour is
oropharyngeal and every HPV− one is oral cavity, the HPV+ arm looks myeloid-depleted (median 376 vs
118 cells). That dataset's own healthy tonsils show the tissue is B-dominated and myeloid-sparse
before any tumour or virus (B:myeloid 52.05, against 0.16 in blood). And in GSE182227, which is
entirely oropharyngeal, **the myeloid gap vanishes — 8.07% vs 7.80% of cells.** Apparent
HPV-associated myeloid depletion in these data is anatomical subsite, not the virus.

**Power after the audit:** restricting to patients with ≥ 100 myeloid cells leaves **17 v 4**
(GSE139324) and **5 v 7** (GSE182227) — about **0.33 power** for a large effect in either. The
Gate 0 power table is superseded; see [STAGE1_CHECKPOINT.md](STAGE1_CHECKPOINT.md) §10.7.

**Replication was attempted and is `NOT EVALUABLE`**
([STAGE5_REPLICATION_CHECKPOINT.md](STAGE5_REPLICATION_CHECKPOINT.md)). GSE309368 (8 paired
oral-cavity SCC patients) yielded **4 complete pairs against a pre-registered floor of 6**, so no
test was run — at n = 4 the smallest attainable p is 0.125. The cause was predicted before
download: the deposited matrices are not cell-called and depth varies ~4,000-fold, so the frozen
classifier measures depth. **The `FCGR2B` finding therefore stands as one-cohort evidence,
unreplicated, and is labelled so throughout.** This is a fourth cohort failing myeloid
recoverability for a fourth technical reason — anatomy, then nothing, then batch, now depth — with
HPV status explaining none of them.

**Stage 4 settled what that means** ([STAGE4_PERCELL_CHECKPOINT.md](STAGE4_PERCELL_CHECKPOINT.md)),
and the answer was half of what was proposed. The high-`FCGR3A` blood cells **are** non-classical
monocytes — `MS4A7`, `LST1`, `CDKN1C`, `TCF7L2` up and `S100A8/9` down in the top decile, all at
p(BH) = 2.23 × 10⁻⁶ — but they form **no separable subset**: Gini among expressing cells is 0.481
in blood against 0.461 in tumour (p = 0.3884). `FCGR3A` is a **continuum, not two populations**, so
the Stage 3 suggestion that a subset "dominates the pseudobulk mean" was corrected in place as too
strong. The verdict is `INDETERMINATE` by the frozen table and was left there rather than upgraded
on a shape argument that was not pre-registered.

**Stage 3 produced the project's first positive result**
([STAGE3_PAIRED_CHECKPOINT.md](STAGE3_PAIRED_CHECKPOINT.md), 2026-12-12). Comparing each patient
to **themselves** across compartments, the inhibitory receptor **`FCGR2B` rises 9.18-fold from
blood to tumour myeloid cells in 21 of 21 patients** (p = 9.54 × 10⁻⁷, the floor p-value at
n = 21; detection 0.041 → 0.316), while the activating receptors move under two-fold and in
opposite directions (`FCGR2A` +1.80×, `FCGR3A` −1.64×). **The Fcγ receptor balance shifts toward
inhibition in the tumour.** The blind pre-registered prediction held; the one labelled
*confirmatory* was falsified, because `FCGR3A` detection rises while its expression falls — and
median genes per cell differs by only 1.07×, so that dissociation is real, not technical.

Stage 2 tested the same genes in the same patients and found nothing. **The difference is the
statistic, not the data:** `FCGR2B` moved nine-fold within patients and was invisible between them.

**Three cohorts have failed the same recoverability gate, each for a different reason**
([STAGE1_CHECKPOINT.md](STAGE1_CHECKPOINT.md) Parts 1–3). GSE139324 fails on **anatomy** — healthy
tonsil yields the same 5–31 myeloid cells as the "collapsing" HPV+ tonsillar tumours. GSE182227,
with anatomy held constant, shows **no difference at all** (myeloid share 8.07% v 7.80%).
GSE226620, also anatomically uniform, fails on a **42-fold batch effect** (p = 0.00013) while HPV
status explains nothing (p = 0.397). **In all three, myeloid recoverability is governed by a
technical or anatomical design factor and HPV status explains none of it.** Three independent
datasets, three distinct confounds, one conclusion — currently the project's best-supported claim.

**The project is re-scoped** ([STAGE0_RESCOPE.md](STAGE0_RESCOPE.md), 2026-12-11). GSE139324
holds tumour **and** blood from the same 26 patients, and the blood arm used only half of it. A
within-patient paired comparison of the circulating versus tumour-infiltrating myeloid
compartment detects **dz = 0.70** at 21 complete pairs, against **d = 1.30** for the unpaired HPV
contrast that returned null — roughly twice the sensitivity, on data already downloaded and
hashed. It also comes with *grounded* directional predictions, which the blood arm lacked:
`FCGR3A` is known high in tissue macrophages and low in blood monocyte-derived ones, and TAMs are
known `FCGR2B`-bright under hypoxia. The second would make the activating:inhibitory **balance**
measurable for the first time, since `FCGR2B` detection in blood is 0.041. **The cost is stated
plainly: only 4 HPV+ patients have complete pairs, so the HPV interaction is not answerable and
HPV becomes a declared-underpowered stratifier. The original HPV question is replaced, not
rescued.**

**Stage 2, blood arm: COMPLETE — bounded null** ([STAGE2_BLOOD_CHECKPOINT.md](STAGE2_BLOOD_CHECKPOINT.md),
2026-12-11). The pre-registered test ran unchanged and found nothing: monocyte `FCGR1A`/`FCGR2A`/`FCGR3A`
BH-adjusted p all 0.7648, with the full 18 v 8 retained. The pre-registered prediction that all
effects would be **d < 0.8** was confirmed (observed |d| ≤ 0.37). **The null is bounded only at
d = 1.3**, so absence is not established — against the effect actually observed this analysis had
0.13 power, and detecting it at 0.80 power would need **~250–285 patients**, about nine times any
cohort this project can assemble. That feasibility bound, and the Stage 1 finding that the apparent
HPV+ myeloid collapse is an anatomical artefact of subsite, are the project's substantive results.
Both are negative and both are quantified.

**Stage 0 has been re-opened** ([STAGE0_REENTRY.md](STAGE0_REENTRY.md), 2026-12-11), verdict
`GO-WITH-CHANGES`. Two findings drive it. GSE139324's **paired PBMC** samples meet G0.3 in both arms
(18/18 and 8/8 myeloid) — the only compartment in this project to do so — giving a powered systemic
analysis from data already in hand, with no pooling and no open items; it is the first thing to run.
And **GSE226620** adds **6 HPV− oropharyngeal pre-treatment primaries** in the per-GSM layout the
existing audit script already reads, taking the pooled subsite-restricted tumour contrast to 11 v 25.
Tumour contrasts move from *adjusting* for subsite to being *restricted* to oropharynx.

**No biological result exists in this repository.** Stage 1 produced counts only; no hypothesis
test of any kind has been run. The B-cell composition difference noted in §10.4 is a candidate
observation, substantially explained by a CD45-sorting confound, and is not an effect.

**Scope, locked 2026-12-10: head and neck squamous cell carcinoma.** Conclusions are restricted to
HPV-associated head and neck tumour immunity. Cervical data are cited for context only; no
cervical claim is made.

## Research question

Does Fcγ receptor expression, resolved by immune cell type and measured at the level of the
individual patient, differ between HPV-associated and HPV-independent HNSCC — and is any such
difference tumour-local or systemic?

The paired peripheral blood arm of the discovery cohort makes each patient their own control for
the second half of that question.

## What this project does not claim

It does not measure IgG Fc glycan composition, and it does not infer glycan composition from
transcript levels. Glycoenzyme transcript abundance is known not to determine immunoglobulin
glycoform output — see STAGE0.md §2.1 for the four primary sources that establish this. The
fucosylation sub-analysis is restricted to `FUT8` for that reason, and is reported with the
inference caveat attached to the result rather than deferred to a limitations section.

## Data

| Accession | Role | n |
|---|---|---|
| GSE139324 | Candidate discovery. **Confounded:** HPV status is inseparable from anatomical subsite (zero HPV− oropharyngeal patients) | 18 HPV− / 8 HPV+ HNSCC, paired TIL and PBMC, CD45+-sorted |
| GSE182227 | **The subsite-controlled test** — all oropharyngeal, so HPV is separable from anatomy here and nowhere else | 11 HPV+ / 5 HPV− oropharyngeal |
| GSE208653 | Context only, cervical lesion progression — no claim rests on it | 9 samples |
| Zenodo 14848069 | Descriptive reference, HPV vaccine systems serology | 80 participants |
| PXD070591, PXD083619 | Methodological reference only | — |

GSE171894 was assessed and struck: at 2 versus 2 patients its smallest attainable p-value is 0.33,
so it cannot produce a significant result at any effect size.

Statistical unit is the patient throughout. Cells are never treated as independent replicates and
cohorts are never pooled.

The two cohorts carry **different confounding structures**, which is the point. In GSE139324 HPV
status cannot be separated from tumour subsite; in GSE182227 it can, because every tumour is
oropharyngeal. A subsite-driven effect appears in the first and vanishes in the second; an
HPV-driven effect appears in both. No claim specifically about HPV rests on GSE139324 alone,
however small its p-value — see STAGE0.md §3.5 and mandated change 9.

## Layout

```
STAGE0.md                                  verification, re-scope, Gate 0 verdict
STAGE1_CHECKPOINT_TEMPLATE.md              nine-part Level 3 report, verdict pre-wired
CHANGELOG.md                               deviations from the frozen spec
scripts/g04_subsite_crosstab.py            Gate 0: HPV x subsite, metadata only
scripts/make_patient_metadata.py           per-patient table every stage joins to
scripts/stage1_fetch.sh                    downloads every file Stage 1 reads
scripts/g02_g03_recoverability_audit.R     the Stage 1 audit
results/stage0/g04_subsite_crosstab.txt    output of the Gate 0 crosstab
results/stage0/patient_metadata.tsv        26 patients x 13 fields, join key `patient`
data/                                      not version-controlled
results/                                   kept: small text outputs only
```

## Running Stage 1

```
bash scripts/stage1_fetch.sh ~/hpv-fcgr-landscape

# cohort 1 - GSE139324, per-GSM filtered matrices
Rscript scripts/g02_g03_recoverability_audit.R \
  ~/hpv-fcgr-landscape/data/raw/gse139324_gsm \
  ~/hpv-fcgr-landscape/results/stage1/g02_g03_audit_gse139324.tsv 200

# cohort 2 - GSE182227, one merged matrix, streamed (179M entries, ~10-20 min)
python3 -I scripts/g02_g03_audit_gse182227.py \
  ~/hpv-fcgr-landscape/data/raw/gse182227 \
  ~/hpv-fcgr-landscape/results/stage1/g02_g03_audit_gse182227.tsv 200

# apply the frozen thresholds
python3 -I scripts/evaluate_gate1.py \
  results/stage1/g02_g03_audit_gse139324.tsv results/stage0/patient_metadata.tsv
python3 -I scripts/evaluate_gate1.py \
  results/stage1/g02_g03_audit_gse182227.tsv --cohort gse182227
```

Requires R with `Matrix`, and Python 3. Roughly 1.1 GB of downloads and ~2 GB extracted. The
GSE182227 loader never materialises the matrix; it streams it once and holds only per-cell
detection of ~28 genes.

The two evaluator calls reproduce the verdicts in [STAGE1_CHECKPOINT.md](STAGE1_CHECKPOINT.md).
Thresholds are hard-coded there from `STAGE0.md` §0 and `CHANGELOG.md` D-5; they are not
parameters.

The patient metadata table is already built and does not need the fetch step, since it reads only
metadata:

```
python -I scripts/make_patient_metadata.py \
  data/raw/cillo_tables/NIHMS1569417-supplement-3.xlsx \
  data/raw/GSE139324_gsm_metadata.txt \
  results/stage0/patient_metadata.tsv
```

It fails loudly rather than silently if the join breaks, if the two HPV annotations disagree, or if
an unmapped tumour-site string appears.

## Subsite sensitivity analysis

Because HPV status and subsite cannot be separated in GSE139324, Stage 1 also asks whether FcγR
genes vary by subsite **within** the HPV− arm, where HPV status is constant: tongue (n=7) against
other oral-cavity tumours (n=9). The deliverable is the ratio of that effect to the HPV effect, not
a p-value.

Its interpretation is deliberately asymmetric. A detected subsite effect means the discovery
cohort's HPV result is uninterpretable for that gene. A null means nothing — the contrast is
powered 0.40 at d = 1.0, about as weakly as the comparison it audits — and may never be written up
as "subsite was checked and does not matter". See STAGE0.md §6.1, which also records why this is a
proxy rather than a test of the axis that actually confounds the cohort.
