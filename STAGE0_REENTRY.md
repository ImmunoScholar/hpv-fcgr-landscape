# Stage 0, re-entry — cohort inventory after the Stage 1 `FAIL`

**Date:** 2026-12-11. **Trigger:** `STAGE1_CHECKPOINT.md` §10.9 — both original cohorts are
structurally unable to support the design. This document re-opens the cohort question only. It does
not change the research question, and it issues no Gate 0 verdict until §5.

**Status: measurements complete; §3 and §4 CORRECTED 2026-12-11 after reading the GSE226620 paper
— see §3.1. Verdict in §5.**

---

## 1. What the re-entry has to fix

Stage 1 established the binding constraint precisely, so this is not an open-ended search.

**The problem.** HPV+ HNSCC is oropharyngeal and HPV− HNSCC mostly is not. In GSE139324 the
crosstab has a **zero cell** (0 HPV− oropharyngeal), making adjustment impossible; in GSE182227
subsite is constant but the HPV− arm is only 5 patients.

**The requirement.** A usable cohort must supply **HPV− oropharyngeal primary tumours**, with
myeloid cells present (so: not T-cell- or CD45-sorted into a T-only product), and processed count
matrices in GEO rather than FASTQ only.

**The quantity that decides everything is the HPV− oropharyngeal count**, because every candidate
has ample HPV+ oropharyngeal patients. That single number is what §3 measures.

---

## 2. What the data already in hand can support — found before searching

Before looking for new cohorts I re-examined what GSE139324 already holds. It has **paired PBMC for
all 26 patients**, already audited. **Blood has no anatomical subsite**, so it is not exposed to the
confound that killed the tumour analysis.

Applying G0.3 unchanged to the 26 PBMC samples:

| Cell type | HPV− | HPV+ | Result |
|---|---|---|---|
| **Mono/mac** | **18/18 (100%)** | **8/8 (100%)** | **MET** |
| NK | 11/18 (61%) | 5/8 (62%) | not met |
| B | 0/18 (0%) | 3/8 (38%) | not met |
| ASC | 0/18 (0%) | 0/8 (0%) | not met |

**This is the only compartment anywhere in this project to meet G0.3 in both arms.** Every patient
has ≥ 216 myeloid cells (medians 584 HPV− and 403 HPV+), so **no patient drops out and the full
18 v 8 survives** — power 0.58 at d = 1.0, the nominal figure from Gate 0, intact.

Detection in blood is also cleaner than in tumour, which is independent evidence the compartment is
well sampled: NK `FCGR3A` **0.735** against myeloid 0.249 (in tumour these were tied at 0.35/0.37,
recorded as a partial failure of sanity check 5), B `FCGR2B` 0.203, myeloid `FCGR2A` 0.336.

**Three honest limits.**

1. **`FCGR2B` is near the floor in blood monocytes — 0.031.** The activating:inhibitory *balance*
   objective therefore has a weak inhibitory arm here. `FCGR2A` and `FCGR3A` and `FCGR1A` are
   measurable; `FCGR2B` would carry wide uncertainty and must be reported as low-detection, not as
   a confident ratio denominator.
2. **Blood is not tumour.** A systemic difference is a different claim from an intratumoural one,
   and the original question was about the tumour microenvironment.
3. **Subsite is removed, but patient characteristics are not.** HPV+ and HPV− HNSCC patients differ
   in smoking, age and stage. Blood escapes the *tissue* confound, not confounding in general.

This is a real, powered, in-hand analysis. It is a narrower question than the proposal's.

---

## 3. Candidate cohorts, measured

GEO searched via E-utilities (`db=gds`, human, GSE only) on oropharyngeal and HNSCC single-cell
terms; 48 series inspected, 5 carried both HPV status and subsite in their sample characteristics.
Every number below was read from the GEO sample records on 2026-12-11, not from a paper.

**Counts are restricted to PRIMARY tumours of the OROPHARYNX.** This restriction is essential and
it demolished two candidates that looked strong on first pass.

| Cohort | HPV− | HPV+ | Layout | Sorting | Notes |
|---|---|---|---|---|---|
| **GSE226620** | **6** | **14** | per-GSM `barcodes`/**`features`**/`matrix` | **whole tumour, unsorted** | all oropharyngeal, all pre-treatment; mixed 3′/5′. **Needs a `features`→`genes` rename, see D-11** |
| GSE182227 | 5 | 11 | one merged matrix | unsorted + 4 CD45-sorted | in hand, audited |
| GSE181919 | 2 | 7 | `UMI_counts.txt.gz` + barcode metadata | whole tumour | 3′ v2; has author cell annotations |
| GSE234933 | 1 | 7 | per-sample `.rds` | whole tumour, neutrophils rescued | CITE-seq; mostly metastases |
| GSE139324 | 0 | 7 | per-GSM triplets | CD45+ sorted | in hand; the zero cell |
| **Pooled** | **14** | **46** | | | |

### 3.1 Correction to my own first reading of GSE226620

**I first recorded 10 HPV− / 20 HPV+ for this cohort. That was wrong, and the error was mine.**
The series holds **30 GSM records, but only 20 are gene-expression libraries** — the other 10
(`GSM7157425`–`GSM7157434`) are **T-cell receptor libraries from patients already counted**, with
`library_strategy: OTHER` and no count matrices. I counted patients twice.

The corrected figure, **14 HPV+ / 6 HPV−**, is confirmed three ways: the GEX records themselves,
the series' own `!Series_overall_design` ("6 were HPV negative and 14 were HPV positive"), and the
paper (PMID 38857913), which states it collected "biopsies from 14 patients with HPV-positive and 6
patients with HPV-negative OPSCC".

**Consequences.** GSE226620 is still the **largest single source** of HPV− oropharyngeal primaries
(6, against GSE182227's 5), but my claim that it "exceeds every other cohort combined" is **false**
— the others together supply 8. The §4 power table is restated below; the headline pooled figure
falls from 18 v 52 to **14 v 46**, and "GSE226620 + GSE182227" falls from 15 v 31 to **11 v 25**.

**Two metadata traps found in the same pass, both of which would corrupt a join.**

1. **An HPV label correction postdates publication.** `!Series_overall_design` carries:
   *"UPDATE: [Aug-07-2025] The titles and hpv states of Samples GSM7080432 and GSM7080433 were
   changed from positive to negative, and those of Samples GSM7080442 and GSM7080443 were changed
   from negative to positive."* Any analysis of this cohort published before August 2025 — including
   the 2024 paper — used **four mislabelled samples**. The metadata fetched on 2026-12-11 is
   post-correction and is the version recorded here.
2. **The correction was applied only to the expression records, so the series now contradicts
   itself.** `GSM7080442` (GEX) says P27 is HPV **+**, while `GSM7157430` (that patient's TCR
   library) still says P27 is HPV **−**; the same holds for P28. **Joining HPV status via the TCR
   records would mislabel two of the fourteen HPV+ patients.** HPV status must be taken from the
   GEX records only.

**Two first-pass readings I had to correct.**

- **GSE234933** showed 13 HPV+ / 2 HPV− oropharyngeal across all 52 samples, which looked useful.
  Restricted to specimens that are *primary oropharyngeal tumours* it is **7 v 1** — 28 of its 52
  samples are distant metastases or locoregional recurrences. It is not a source of the missing
  cell.
- **GSE181919** showed 13 HPV+ / 4 HPV− across all 37 samples. Its series mixes leukoplakia,
  non-tumoral surrounding tissue and metastatic tumours; primary cancers only give **7 v 2**.

**GSE226620 is still the most valuable new cohort**, though by a far narrower margin than I first
reported (§3.1). Verified directly:

- 20 gene-expression samples, `tissue: Oropharynx, HNSCC` for all, **14 HPV+ / 6 HPV−**.
- **All biopsies are pre-treatment.** The paper: "tonsil or base of tongue tumor biopsies **prior to
  immunotherapy**". Open item 1 of the first draft is therefore **resolved favourably** — treatment
  is not a confound for a baseline comparison. 10 of the 20 patients subsequently entered a
  neoadjuvant immunotherapy trial, which is a mild selection consideration, not a treatment effect
  on the sampled tissue.
- **Whole-tumour enzymatic dissociation with no immune sort** (Miltenyi Human Tumor Dissociation
  Kit), so myeloid cells are present. The paper is about CD161⁺ TRM cells, but the deposited data
  is whole tumour.
- Severance Hospital, Seoul, **Republic of Korea**, resected 2018–2020, prospectively enrolled. HPV
  status by p16 IHC plus HPV16 strain detection.
- **New confound for pooling: ancestry.** This is a Korean cohort; GSE139324 and GSE182227 are North
  American. `FCGR2A` (H131R) and `FCGR3A` (V158F) carry functional polymorphisms whose frequencies
  differ by ancestry, and `FCGR3B` is copy-number variable. For an FcγR project specifically, that
  is a substantive concern about pooling, not a formality.
- Per-GSM `barcodes.tsv.gz` / `features.tsv.gz` / `matrix.mtx.gz` — **the exact layout
  `scripts/g02_g03_recoverability_audit.R` already reads.** No new loader needed.
- `features.tsv.gz`: 60,675 rows, 3 columns, **all `Gene Expression`** — no antibody-capture rows
  to filter out. Contains `FCGR1A`, `FCGR1B`, `FCGR1C`, `FCGR2A`, `FCGR2B`, **`FCGR2C`**,
  `FCGR3A`, **`FCGR3B`**, `FCGRT` — a fuller FcγR annotation than GSE139324's.
- Sizes: ~14 MB per sample matrix; `GSE226620_RAW.tar` = **908,851,200 B**. Series also ships
  `countdata_immune.rds.gz` and `metadata_immune_tcr.tsv.gz` (pre-annotated immune cells).

---

## 4. Power, computed before committing

Exact Mann-Whitney for n ≤ 20, normal approximation above, α = 0.05 two-sided, 30,000 simulations.
Primary oropharyngeal only, so **subsite is held constant by restriction rather than adjustment** —
which is the whole point, since adjustment was impossible.

**Corrected per §3.1.** The figures in the first draft of this section were computed on
TCR-inflated counts and are struck.

| Design | n (HPV− v HPV+) | d=0.6 | d=0.8 | d=1.0 |
|---|---|---|---|---|
| GSE182227 alone (what Stage 1 left) | 5 v 11 | 0.14 | 0.23 | 0.34 |
| GSE226620 alone | **6 v 14** | 0.18 | 0.30 | 0.43 |
| **GSE226620 + GSE182227** | **11 v 25** | 0.34 | **0.55** | **0.74** |
| All five pooled | **14 v 46** | 0.47 | **0.71** | **0.88** |

~~Struck: 10 v 20 → 0.49/0.68; 15 v 31 → 0.67/0.85; 18 v 52 → 0.80/0.94 at d=0.8/1.0.~~

For reference, Stage 1 left the tumour myeloid contrast at 0.26–0.38 (17 v 4 and 5 v 7) and the
blood contrast of §2 at 0.41–0.58 (18 v 8).

**No design now reaches 0.80 power at d = 0.8.** The best is the full five-cohort pool at 0.71,
which requires harmonising five cohorts across three chemistries, two sorting strategies and at
least two ancestries. GSE226620 + GSE182227 — the realistic two-cohort design — gives **0.55 at
d = 0.8 and 0.74 at d = 1.0**: better than anything Stage 1 left, and roughly comparable to the
blood arm, which needs no new data at all.

---

## 5. Gate 0 re-entry verdict

**`GO-WITH-CHANGES`.** The design is feasible again, on a different cohort basis, with a reduced
scope. Three things changed relative to the original Stage 0.

**5.1 The primary cohort changes.** GSE226620 becomes the discovery cohort, with GSE182227 as the
pooled second cohort. GSE139324 is retained **only** for the blood analysis of §2 and for the
anatomy finding; it contributes nothing to a subsite-controlled tumour contrast.

**5.2 The design changes from adjustment to restriction.** Every tumour contrast is computed
**within oropharyngeal primary tumours only.** Subsite is not modelled, adjusted or matched — it is
excluded by construction. Oral-cavity and laryngeal patients are dropped even where available,
because including them reintroduces exactly the confound Stage 1 measured.

**5.3 The objectives are re-ranked by what is now powered.**

| Objective | Status after re-entry |
|---|---|
| FcγR balance in myeloid cells, oropharynx-restricted | **Co-primary.** 11 v 25 pooled, 0.74 power at d=1.0; carries open items 2, 3 and 5 |
| Systemic (PBMC) myeloid FcγR, HPV+ vs HPV− | **Co-primary, and the one to run first.** 18 v 8, in hand, G0.3 already MET, no open items |
| FcγR in NK | **Exploratory.** Failed G0.3 in every tumour cohort; 61% in blood |
| Fc glycosylation machinery in ASC/B | **Exploratory, `FUT8` only.** Unchanged from Gate 0's re-scope |
| The anatomy/confound finding | **Reportable now.** Two cohorts plus healthy tonsil |

**Open items.**

1. ~~Are all GSE226620 samples treatment-naive primaries?~~ **RESOLVED 2026-12-11, favourably.**
   The paper states the biopsies were taken "prior to immunotherapy". Treatment is not a confound
   for a baseline comparison. Resolving it also uncovered the counting error of §3.1 and the two
   label traps, which is why reading it first was the right order.

   *(original wording of this item, retained:)* **Are all 30 GSE226620 samples treatment-naive?** The study is an immunotherapy
   cohort, and its title concerns clinical benefit. If some samples are on-treatment or
   post-treatment biopsies, the usable n falls and treatment becomes a confound. **This is the item
   that could still sink the re-entry**, because GSE226620 carries the whole HPV− arm. The sample
   characteristics expose `tumor stage` but no treatment field, so this needs the paper.
2. ~~Myeloid recoverability in GSE226620 is unmeasured.~~ **CLOSED 2026-12-12: NOT USABLE.**
   Audited; `FAIL -> STOP`. G0.2 NOT MET (HPV- 2 of 6) and G0.3 NOT MET for all four types. The
   cause is a **42-fold batch effect** on myeloid recovery (p = 0.00013) while HPV explains
   nothing (p = 0.397), and the only batch with recoverable myeloid cells carries 8 HPV+ against
   2 HPV-. **The pooled tumour contrast of §4 no longer exists.** See `STAGE1_CHECKPOINT.md`
   Part 3 and `CHANGELOG.md` D-13.
3. **Cross-cohort pooling is a substantial burden, larger than first thought.** Three chemistries,
   two sorting strategies, and **at least two ancestries** — and `FCGR2A`/`FCGR3A` carry
   ancestry-varying functional polymorphisms, which matters more here than for most projects.
   Pooling needs cohort as a stratification factor and a pre-registered rule for what cross-cohort
   disagreement means.
5. **HPV status must be read from the GEX records only** in GSE226620, never the TCR records (§3.1).

**The honest ranking after correction.** The blood arm (§2) is now the **strongest available
analysis**: 0.41/0.58 power, gate already met, data already downloaded and audited, no pooling, no
ancestry mixing, no chemistry harmonisation. The two-cohort tumour design is comparable in power
(0.55/0.74) but carries items 2, 3 and 5 as unretired risk. That reverses the priority the first
draft of this document implied.
4. **Novelty must be re-measured** against GSE226620 and GSE181919, which have been analysed by
   their original authors and by reuse studies. The Gate 0 novelty search predates these cohorts
   entering scope.

**Why not a `STOP`.** The binding constraint of Stage 1 is loosened, though less than the first
draft claimed: **14 HPV− oropharyngeal primary tumours** with usable data against the 5 Stage 1 had, and a
separately powered, already-validated blood analysis that needs no new data at all.

**5.4 What must not happen.** No threshold from `STAGE0.md` §0 is restated, relaxed or
re-derived here. G0.2 and G0.3 apply to GSE226620 as frozen, with its own arm sizes translated by
the ≥ 75%-per-arm rule already pre-registered in `CHANGELOG.md` D-5 — for 10 HPV− and 20 HPV+ that
is **5 of 6** and **11 of 14** (0.75 × 6 = 4.5 → 5; 0.75 × 14 = 10.5 → 11). Recorded now, before
the cohort is downloaded. The first draft said 8 of 10 and 15 of 20 on the inflated counts; the rule
is unchanged, only the arm sizes were wrong.

---

## 6. Next actions, in order

1. ~~Resolve open item 1.~~ **Done** — all biopsies are pre-immunotherapy; usable n is
   14 HPV+ / 6 HPV−.
2. Fetch GSE226620 (`GSE226620_RAW.tar`, 908,851,200 B) and run the **existing** R audit on it.
   **Correction (D-11): the layout DOES need one step** — the script looks for `_genes.tsv`
   (line 90) and this series ships `_features.tsv.gz`. Rename the staged copies; do not edit the
   script, or the result stops being comparable with Stage 1. Record the sha256 **to a file** this time.
3. Evaluate G0.2/G0.3 against the counts in §5.4.
4. Re-measure novelty with the new cohorts in scope.
5. Only then: write the revised Stage 0 and a new Stage 1 checkpoint.

The blood analysis of §2 is independent of all five steps and could proceed in parallel, since its
gate is already met and its data is already downloaded and audited.
