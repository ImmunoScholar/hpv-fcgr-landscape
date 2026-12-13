# Stage 1 — Level 3 checkpoint report

**Gate:** single-cell dataset validation and cell-type recoverability, criteria G0.2 / G0.3 as
frozen in `STAGE0.md` §0.
**Date:** 2026-12-11; Part 3 added 2026-12-12.
**Verdict: `FAIL` → `STOP` on ALL THREE cohorts.** Part 1 (§1–§9) covers GSE139324, audited
2026-12-10. **Part 2 (§10) covers GSE182227, audited 2026-12-11**, which closes the §5.3 gap.
**Part 3 (§11) covers GSE226620, audited 2026-12-12.** No cohort has a cell type meeting G0.3 in
both HPV arms — and each fails for a different, identified reason (§11.5).

Read §10 before acting on §5–§7: the second cohort **confirms the §2.2 anatomy finding** and
**removes** the main reason for hope that §7 left open.

**Inputs:**

| Input | Status |
|---|---|
| `results/stage1/g02_g03_audit_gse139324.tsv` | run 2026-12-10, 63 samples, 63 columns |
| `results/stage0/patient_metadata.tsv` | built at Gate 0, 26 patients |
| `results/stage1/gate1_evaluation.txt` | `scripts/evaluate_gate1.py`, thresholds hard-coded from §0 |
| `results/stage1/anatomy_diagnostic.txt` | the §2.2 finding below |
| sha256 of raw archives | recorded 2026-12-11, see §3.6 |

---

## 1. What we intended to establish

*Frozen before the audit ran.*

Whether the cells the primary analysis depends on are present per patient in numbers supporting
patient-level pseudobulk, and whether the FcγR genes are detectable in them. G0.2: ASCs ≥ 20 in
≥ 6/8 HPV+ and ≥ 14/18 HPV− TIL samples. G0.3: ≥ 100 cells of a type with non-zero `FCGR2A`,
`FCGR2B`, `FCGR3A` detection, in ≥ 75% of patients **in each HPV arm**. This stage produces counts
only. No biology, no HPV comparison.

---

## 2. What we actually established

### 2.1 Both criteria fail, and nothing passes in both arms

**G0.2 NOT MET in either arm.** ASCs reach 20 in **6 of 18** HPV− (needed 14) and **4 of 8** HPV+
(needed 6).

**G0.3 NOT MET for every cell type**, because no type clears the bar in *both* arms:

| Cell type | HPV− | HPV+ | Result |
|---|---|---|---|
| Mono/mac | 17/18 (94%) ✓ | **4/8 (50%)** ✗ | NOT MET |
| NK | 5/18 (28%) ✗ | 1/8 (12%) ✗ | NOT MET |
| ASC | 1/18 (6%) ✗ | 0/8 (0%) ✗ | NOT MET |
| B | 3/18 (17%) ✗ | 6/8 (75%) ✓ | NOT MET |

**Cell types meeting G0.3 in both arms: none.** The myeloid compartment is abundant in HPV− and
scarce in HPV+; the B compartment is the exact mirror image. There is no shared substrate.

### 2.2 The reason is anatomical, and this dataset contains its own control

The HPV+ arm is not uniformly cell-poor — it is *myeloid*-poor and *B*-rich. All four HPV+ tumours
that fail the myeloid threshold are base-of-tongue or tonsil, and they are B-cell dense:

| Sample | Site | Mono/mac | B |
|---|---|---|---|
| HNSCC_19_TIL | Base of tongue | 28 | 145 |
| HNSCC_20_TIL | Base of tongue | 31 | 171 |
| HNSCC_21_TIL | Base of tongue | 27 | 933 |
| HNSCC_22_TIL | Tonsil | 62 | 755 |

GSE139324 includes **five healthy-donor tonsil samples**, processed identically. They supply the
anatomical baseline that §3.5 said the tumour cohort lacked:

| Group | n | Mono/mac (median) | B (median) | B : myeloid |
|---|---|---|---|---|
| Healthy tonsil | 5 | **17** | **988** | **52.05** |
| Healthy blood | 6 | 408 | 64 | 0.16 |
| HPV− TIL (oral cavity) | 18 | 348 | 68 | 0.20 |
| HPV+ TIL (oropharynx) | 8 | **90** | **168** | **5.20** |

Healthy tonsil — no tumour, no virus — has 5–31 myeloid cells, the same range as the four failing
HPV+ tumours (27–62). The B:myeloid ratio goes 0.16 in blood → 0.20 in oral-cavity tumour → 5.20 in
oropharyngeal tumour → 52 in healthy tonsil. **The HPV+ immune composition tracks the tissue of
origin, which is lymphoid.** Oropharyngeal tumours arise in Waldeyer's ring; a B-dominated,
myeloid-sparse infiltrate is what that tissue looks like before any malignancy or virus.

This does not prove the virus contributes nothing. It establishes that the composition difference
§3.5 warned about is **measured, large, and present in non-malignant tissue of the same site** — so
it cannot be attributed to HPV. It converts the Gate 0 collinearity finding from a statistical
worry into a demonstrated anatomical gradient with an internal baseline.

*Caveat: healthy tonsil is not HPV− oropharyngeal tumour, so it does not fill the empty cell of
§3.5. It shows the mechanism by which subsite confounds, not the magnitude of a tumour-level
subsite effect.*

### 2.3 The pre-registered predictions

| Prediction (`STAGE0.md` §3.4) | Outcome |
|---|---|
| 1. "G0.2 will likely PASS" | **FALSIFIED.** 6/18 and 4/8, both short |
| 2. "G0.3 at risk for NK specifically" | **CONFIRMED.** 28% and 12% |
| 3. "Mono/mac will pass G0.3 comfortably" | **HALF FALSIFIED.** 94% in HPV−, 50% in HPV+ |

Prediction 1 was wrong because it generalised from a single validation sample. `HNSCC_1_TIL` had
80 ASCs — the **second highest of all 26 patients** (max 123, median 15). I predicted a cohort
distribution from the tail of it. The validation run was correct for what it was for, which was
proving the code works; it was never evidence about the cohort, and I treated it as though it were.

---

## 3. Evidence

### 3.1 Per-patient TIL counts

| | Mono/mac | NK | ASC | B |
|---|---|---|---|---|
| HPV− median (range) | 376 (94–880) | 56 (5–1148) | 15 (1–123) | 70 (3–575) |
| HPV+ median (range) | 118 (27–712) | 37 (7–155) | 22 (5–48) | 171 (38–933) |

ASC counts per patient, HPV−: 80, 123, 11, 4, 2, 15, 7, 1, 72, 77, 58, 39, 15, 14, 5, 6, 9, 17.
HPV+: 9, 48, 5, 22, 42, 5, 23, 8.

Full table: `results/stage1/g02_g03_audit_gse139324.tsv`.

### 3.2 FcγR detection rate, median across TIL samples with ≥ 30 cells of the type

| Cell type | n samples | `FCGR1A` | `FCGR2A` | `FCGR2B` | `FCGR3A` | `FCGR3B` |
|---|---|---|---|---|---|---|
| Mono/mac | 24 | 0.298 | **0.578** | 0.312 | 0.368 | 0.007 |
| NK | 19 | 0.018 | 0.040 | 0.029 | **0.349** | 0.000 |
| ASC | 8 | 0.013 | 0.170 | **0.317** | 0.087 | 0.007 |
| B | 21 | 0.007 | 0.029 | 0.229 | 0.012 | 0.000 |

### 3.3 Glycosylation genes in ASCs, median over the 8 samples with ≥ 30 ASCs

`MGAT1` 0.603 · `MGAT2` 0.400 · `ST6GAL1` 0.378 · `FUT8` **0.248** · `B4GALT1` 0.200 ·
`MAN2A1` 0.121 · `MAN2A2` 0.048 · `MGAT3` **0.004**.

`MGAT3` at 0.4% confirms fact #25. `FUT8` at 0.248 across only 8 evaluable patients is far too thin
for the sub-analysis, independently of G0.2.

### 3.4 GSE182227

> **RESOLVED 2026-12-11 — the audit ran. Its results are §10.** This subsection records the state
> at the time of the Part 1 run; read it as history, not as the current position.

**Not audited at the time of this report — no numbers existed for this cohort.** The loader for its
merged matrix did not exist
when the audit ran (D-2). It has since been **written and self-tested**, but only against a
synthetic fixture; it has never been run on the real matrix. Nothing in this report is a GSE182227
result.

Two confounds in that cohort were found in its GEO metadata while writing the loader, and are new
to the record (`STAGE0.md` §3.3): **CD45 sorting is confounded with HPV** (all 4 patients with
sorted fractions are HPV+; all 5 HPV− patients are single unsorted libraries), and **chemistry is
confounded with HPV** (the only two 5′ libraries are both HPV+). GSE182227 is still the only
subsite-controlled cohort, which is why it was promoted — but it is not a clean one.

### 3.5 Subsite sensitivity analysis (§6.1)

**Not run.** It presupposes a myeloid substrate in both arms, which §2.1 shows does not exist in
GSE139324. Running it now would measure something, but not what it was specified to measure.

---

### 3.6 Provenance, recorded 2026-12-11

Hashed on the machine that produced the audit. The GSE139324 tar matches the byte size recorded as
fact #10 at Gate 0 (569,436,160 B), and the extracted tree holds **189 files = 63 samples × 3**.

| File | Bytes | sha256 |
|---|---|---|
| `GSE139324_RAW.tar` | 569,436,160 | `b262e25d711f01173330b3d9d388a9004a19eb04a4967451d7d1d0f04bb0f52f` |
| `gse182227/OPSCC.mtx.gz` | 565,901,301 | `6ab23e09c332301e7c18fb0539794d5f9ed20f5c0cd41a19322ff1218365a869` |
| `gse182227/barcodes.txt.gz` | 324,357 | `a6bc239f562ee8fd7a7cdc2e68cf54b25d67e4fe764eeafff9d474f14013041e` |
| `gse182227/genes.txt.gz` | 129,645 | `50e56290af2008c63914f99933b5ecb843c13f5b39ad104e909a0e2ea4cc47d6` |

Measured GSE182227 format facts, which the loader asserts: barcodes **70,970**, genes **33,701**,
matrix header `33701 70970 179053703` so **genes are rows** and there are **179,053,703 non-zero
entries**; **34 duplicated symbols**; and `genes.txt.gz` has **one column of bare symbols**
(`RP11-34P13.3`, `FAM138A`), *not* the two-column form GSE139324 uses — the loader selects the
column by counting them rather than assuming. Barcodes are `OP10_AAACCCAAGAACGTGC-1`, i.e. prefix,
underscore, cell barcode.

This closes check 7 as a provenance record. It does not change the verdict: the hashes were taken
after the audit, so they pin the files as they stand now rather than proving the audit read these
bytes. The size and file-count agreement with Gate 0 is the supporting evidence.

---

## 4. Sanity checks performed

| # | Check | Kind | Result |
|---|---|---|---|
| 1 | Matrix dims match genes × barcodes for every GSM | data | **PASS** — 63/63, no abort |
| 2 | Symbols from column 2, duplicates summed | data | **PASS** — 33,660 features after collapse from 33,694 |
| 3 | No `*-AS1` transcript entered a gene set | data | **PASS** — exact match only |
| 4 | Outcome genes excluded from their own cell-type markers | data | **PASS** — `FCGR3A` not in the myeloid or NK marker sets |
| 5 | Biological ordering of FcγR across cell types | data | **PARTIAL** — see below |
| 6 | 26 TIL + 26 PBMC + 11 HD present, HPV split 18/8 | data | **PASS** — exactly |
| 7 | sha256 of raw archives recorded | data | **FAIL at the time of the run**, closed 2026-12-11 — §3.6 |
| 8 | Patient is the statistical unit; no cell-level test | reporting duty | PASS — no test of any kind was run |
| 9 | R0.1 intervals on estimates | reporting duty | n/a — counts only, no estimates |
| 10 | R0.2 minimum detectable effect on nulls | reporting duty | n/a — no null reported |
| 11 | R0.3 glycosylation caveat attached | reporting duty | PASS — §3.3 reports detection only |

**Check 5 in detail.** Three of four sub-clauses hold cleanly: `FCGR2B` is highest in ASC/B
(0.317/0.229 vs 0.029 in NK), `FCGR3B` is ≈ 0 everywhere (max 0.007), and `FCGR1A`/`FCGR2A` are
highest in myeloid (0.298/0.578 vs 0.018/0.040 in NK). The clause "`FCGR3A` highest in NK" does
**not** hold: myeloid 0.368 vs NK 0.349, effectively tied.

This is not an indexing error. CD16 is expressed by non-classical monocytes, so a combined
`MONO_MAC` compartment containing them is expected to rival NK for `FCGR3A` — and NK remains an
order of magnitude above B and ASC, which is the discriminating signal. The check as I wrote it was
too strict for a combined myeloid compartment. **It is recorded here, not rewritten**, per the
standing rule; `CHANGELOG.md` D-3 logs the wording defect.

---

## 5. Potential problems

### 5.1 The counts are a demonstrable floor, not an annotation

The marker rules are conjunctive detection on a sparse filtered matrix, so every count
underestimates the true cell number. `STAGE0.md` §6 assumption 5 said so before the data arrived.
A clustering-based annotation would return higher counts, and four of the eight HPV+ myeloid counts
(27, 31, 27, 62) are close enough to 100 that better annotation might cross some of them.

**This does not overturn the verdict, and re-measuring to seek a pass would be result-shopping.**
The direction of that repair favours the outcome we want, which is the suspicious direction, so it
needs the strictest treatment. If it is done at all, the admissible range and predicted direction
must be fixed first, and it must be framed as a *different* measurement rather than a correction of
this one. §7 states what I recommend instead.

Note also that the §2.2 anatomical pattern is **robust to this concern in its relative form**:
healthy tonsil was measured with the identical markers and shows the same myeloid sparsity, so the
site gradient is not an artefact of marker stringency.

### 5.2 One threshold now looks arguable — recorded, not moved

The ≥ 100-cell bar is reasonable for per-patient pseudobulk, but applying it to a conjunctive floor
rather than to an annotated count conflates two things. That ambiguity is a defect in my §0
wording, not grounds to change the number. Logged as `CHANGELOG.md` D-3.

### 5.3 Stage 1 was incomplete — two gaps, both since closed

> **Both closed 2026-12-11.** Gap 1 by the audit in §10, gap 2 by the hashes in §3.6. Retained as
> the record of what was outstanding when the Part 1 verdict was issued.

1. **GSE182227 was never audited.** `STAGE0.md` §6 requires per-patient counts in *both* cohorts,
   but `scripts/g02_g03_recoverability_audit.R` only reads per-GSM triplets. GSE182227 is a single
   merged matrix whose sample identity lives in the barcode prefix, so it needed a different loader
   that did not exist — the script could not have been pointed at it. A planning gap in my Stage 1
   tooling, not a property of the data and not a silent failure: the script's empty-set guard was
   tested and exits 1 writing nothing. Logged as `CHANGELOG.md` D-2, with a correction to my first,
   false account of the cause. **It matters more than anything else in this report**, because
   mandated change 9 made GSE182227 the subsite-controlled test cohort.

   **Now addressed in tooling, not in results:** `scripts/g02_g03_audit_gse182227.py` streams the
   merged matrix once (it never materialises it), reproduces the R script's marker rules, dedup and
   feature floor exactly, and sums each patient's fractions. Self-tested on a synthetic fixture at
   the real dimensions (33,701 × 70,970): per-patient totals came out as predicted by hand
   (OP4 = 2543 + 2463 = 5006; OP35 = 406 with its lymph node and normal excluded), and four
   tampering tests — displaced cell, unknown prefix, missing matrix, truncated gene list — each
   exited 1 and wrote no output. Writing it surfaced D-4 and D-5. **It has not been run on the real
   data.**
2. **No sha256 was recorded at run time** for `GSE139324_RAW.tar` or `GSE182227_OPSCC.mtx.gz`. The
   fetch script prints them; the output was not captured. **Closed 2026-12-11** by hashing the files
   in place — §3.6. The residual weakness is that the hashes post-date the audit, so they pin the
   current bytes rather than proving what the audit read; the tar's size and its 189-file extraction
   both agree with Gate 0, which is the best available corroboration. For future stages the fetch
   script's hash output must be captured to a file, not read off the terminal.

---

## 6. Upstream assumptions that matter

*Frozen before the audit ran.*

1. GEO ships Cell Ranger **filtered** matrices; cells lost at cell-calling are unrecoverable here.
   **Tested by G0.2 and the answer is adverse** — not because ASCs were filtered out, but because
   they are genuinely scarce in CD45+-sorted tumour at ~2,000 cells/sample.
2. The CD45+ sort fixes the denominator; all composition is proportion-of-immune.
3. HPV labels are sound — 26/26 concordant across two independent annotations. **Still holds, and
   it matters here:** the composition difference in §2.2 cannot be explained by mislabelling.
4. HPV is inseparable from subsite in GSE139324. **Still holds, and §2.2 strengthens it with
   internal evidence.** Nothing in Stage 1 relieves it.
5. The §3.2 marker definitions are crude by design — a floor, not an annotation. **Confirmed, and
   this is now the main interpretive limit on the verdict.** See §5.1.

---

## 7. Downstream consequences

- **The `FUT8` sub-analysis is reported as NOT EVALUABLE**, never as a null result. Only 8 of 26
  patients have ≥ 30 ASCs and `FUT8` detection there is 0.248. This is the pre-registered
  consequence of a G0.2 failure, applied as written.
- **NK is dropped** from the primary analysis. The ADCC arm cannot rest on 37 cells per HPV+
  patient.
- **The myeloid FcγR comparison cannot be made in GSE139324.** Half the HPV+ arm lacks the cells,
  and §2.2 indicates the shortfall is anatomical, so it will not be fixed by a different threshold
  or a bigger slice of the same cohort.
- **Power table `STAGE0.md` §4 must be recomputed** before any Stage 2 test. Restricting to
  patients with ≥ 100 myeloid cells leaves **17 HPV− vs 4 HPV+**, not 18 vs 8. Exact two-sided
  Mann-Whitney at 17 v 4 has a smallest attainable p of 1.0 × 10⁻³ and power far below the §4
  figures. That recomputation is required, not optional.
- **The next action is the GSE182227 audit**, not a reworking of GSE139324. It is pre-specified
  Stage 1 work (§6), it is the cohort where subsite is controlled, and it is whole-tumour rather
  than CD45+-sorted so its myeloid yield may be entirely different. Until it is done, no statement
  about project viability is supportable in either direction. Its G0.2 counts and the predicted
  direction are pre-registered in `CHANGELOG.md` D-5, written before the matrix was read: **4 of 5
  HPV− and 9 of 11 HPV+ at ≥ 20 ASCs; G0.2 predicted to fail there too**, because unsorted whole
  tumour dilutes immune cells relative to a CD45+ sort; **if G0.3 passes anywhere in that cohort it
  passes for mono/mac.**
- **GSE139324 retains two legitimate uses**: the paired blood-versus-tumour contrast within
  patients, and the descriptive FcγR landscape in the myeloid-rich HPV− arm. Neither is a claim
  about HPV.

---

## 8. Verdict

**`FAIL` → `STOP`**, per the mapping frozen in `STAGE1_CHECKPOINT_TEMPLATE.md` §8: G0.2 not met,
and G0.3 not met for mono/mac, NK and ASC. Check 7 in §4 also failed, which independently mandates
at least a `HOLD`.

`STOP` means this gate is not passed and Stage 2 does not begin on this cohort. It does not mean
the project is abandoned: the stop-the-line rule requires tracing upstream before deciding that,
and §5.3 shows a required part of Stage 1 was never executed.

**Stop-the-line trace.** The earliest stage this could originate from is the Stage 0 cohort choice.
GSE139324 was selected for size and for its paired blood arm. §3.5 had already established that
every HPV+ tumour in it is oropharyngeal. What I failed to carry forward is that oropharyngeal
means *lymphoid* tissue, and that a lymphoid site predicts a myeloid-sparse infiltrate — which is
visible in this dataset's own healthy tonsils. The confounding finding and the substrate failure
have the same single cause, and the second was foreseeable from the first at Gate 0. Prior outputs
remain trustworthy: nothing in Stage 0 is contradicted, and §2.2 reinforces §3.5.

---

## 9. Why

No cell type has ≥ 100 cells in ≥ 75% of patients in both HPV arms, so there is no compartment in
which an HPV contrast can be computed at patient level in this cohort. The myeloid compartment
fails in the HPV+ arm at 4 of 8, and the §2.2 evidence — a B:myeloid ratio of 0.20 in oral-cavity
tumours, 5.20 in oropharyngeal tumours, and 52 in healthy tonsil measured with identical markers —
indicates that shortfall is a property of the tissue the HPV+ tumours grow in, not of the virus or
of the assay. A threshold change would not repair that; it would only hide it.

The restricted `FUT8` sub-analysis is not evaluable on 8 patients at 0.248 detection, exactly as
the G0.2 failure branch anticipated.

The decisive unknown is GSE182227, which was never audited because the loader for its merged
matrix was never written. Everything about whether this project has a primary analysis now rests
on that cohort, where both arms sit in the same tissue.

> **ANSWERED 2026-12-11 — §10.** GSE182227 also fails, by a narrower margin (mono/mac 5/5 HPV− and
> 7/11 HPV+, needing 9). It confirms the anatomy explanation above: with subsite held constant the
> myeloid gap disappears, 8.07% against 7.80% of cells. It leaves **5 v 7** for a myeloid contrast,
> about 0.33 power for a large effect. There is no primary analysis in either cohort.

---

## Change control

Deviations logged in `CHANGELOG.md`: **D-2** (GSE182227 audit not implemented, plus a correction
to my own false account of why), **D-3** (check-5 wording too strict for a combined myeloid
compartment; G0.3 threshold ambiguity between floor and annotation), **D-4** (`STAGE0.md` §3.3's
exclusion rule would have deleted OP35's tumour), **D-5** (G0.2 counts for GSE182227,
pre-registered before its data was read). **No threshold was altered.**

---

# Part 2 — GSE182227, audited 2026-12-11

Closes the §5.3 gap. Inputs: `results/stage1/g02_g03_audit_gse182227.tsv` (16 patients, tumour
only, fractions summed), `results/stage1/gse182227_diagnostic.txt`. Loader
`scripts/g02_g03_audit_gse182227.py`, thresholds applied by `scripts/evaluate_gate1.py
--cohort gse182227` with the counts pre-registered in `CHANGELOG.md` D-5 **before this run**.

## 10.1 Verdict

**`FAIL` → `STOP`.** No cell type meets G0.3 in both arms.

| Criterion | HPV− (n=5) | HPV+ (n=11) | Result |
|---|---|---|---|
| **G0.2** ASC ≥ 20 | **4/5 — MET** | 7/11, needed 9 | NOT MET |
| G0.3 mono/mac | **5/5 (100%)** | **7/11 (64%)**, needed 9 | NOT MET |
| G0.3 ASC | 2/5 (40%) | 6/11 (55%) | NOT MET |
| G0.3 B | 1/5 (20%) | 6/11 (55%) | NOT MET |
| G0.3 NK | 0/5 (0%) | 2/11 (18%) | NOT MET |

This is a **much narrower failure** than Part 1's. Mono/mac missed by two patients, and the HPV−
arm cleared G0.2 — the first arm anywhere in this project to do so.

## 10.2 The anatomy finding of §2.2 is confirmed by an independent cohort

This is the substantive result of Stage 1. GSE182227 is entirely oropharyngeal, so subsite is held
constant by construction. Cell-type share of all cells per patient, medians:

| Compartment | HPV− | HPV+ | |
|---|---|---|---|
| **Mono/mac** | **8.07%** | **7.80%** | indistinguishable |
| ASC | 2.29% | 2.69% | indistinguishable |
| NK | 0.75% | 1.10% | small, both tiny |
| B | 0.72% | 5.69% | see §10.4 |

In GSE139324, where every HPV+ tumour is oropharyngeal and every HPV− one is oral cavity, the
myeloid medians were 376 vs 118 cells. **Hold anatomy constant and the myeloid gap disappears
entirely — 8.07% versus 7.80%.** The cohort promoted specifically to separate HPV from subsite did
exactly that, and the answer is that the apparent HPV-associated myeloid depletion of Part 1 is
**not attributable to HPV**. Together with the healthy-tonsil baseline of §2.2, this is now
supported by two cohorts and a non-malignant control.

## 10.3 Why G0.3 failed here: cells sequenced, not cells present

Three of the four failing HPV+ patients are the three **smallest libraries**, and their myeloid
*shares* are entirely normal:

| Patient | Cells | Mono/mac | Share | |
|---|---|---|---|---|
| OP35 | 406 | 33 | 8.1% | normal share, too few cells |
| OP13 | 744 | 69 | 9.3% | normal share, too few cells |
| OP17 | 1,163 | 67 | 5.8% | normal share, too few cells |
| OP5 | 2,664 | 43 | **1.6%** | genuinely myeloid-poor |

For comparison OP19 (HPV−) passes on 2,274 cells at a 5.6% share. So the gate failed for depth in
three patients and for biology in one. **This is a different failure mode from Part 1**, where the
shortfall tracked anatomy rather than library size.

**FcγR detection was almost never the binding constraint.** Every patient with ≥ 100 cells of a
type also cleared the non-zero `FCGR2A`/`FCGR2B`/`FCGR3A` clause, in every arm and type, with a
single exception (one HPV− patient among the three with ≥ 100 ASCs). The gate failed on cell counts
alone.

## 10.4 The B-cell signal: promising, then substantially explained by the sorting confound

B cells are the one compartment that looked like a genuine HPV effect — 0.72% versus **5.69%**,
roughly 8×, surviving anatomical matching, which the myeloid gap did not.

**It does not survive the CD45 confound.** All four patients with sorted CD45+/CD45− fractions are
HPV+; no HPV− patient is sorted (`STAGE0.md` §3.3). Dropping those four:

| | HPV− (n=5) | HPV+ (n=7, unsorted only) |
|---|---|---|
| B cells, median | 0.72% | **2.02%** (was 5.69%) |
| B cells, range | 0.09–7.81% | 0.00–13.68% |

The median difference falls by roughly three quarters and the ranges overlap almost completely
(HPV+ spans 0.00% to 13.68%). **It remains a candidate observation and nothing more.** It is not
tested here and must not be reported as an effect. Had the four sorted patients not been flagged at
§3.3, this would have looked like the project's headline result.

## 10.5 A hypothesis I raised and then falsified

OP5 has NK = 545 cells, 20.5% of its library, far outside every other patient. I suspected `CD3E`
dropout at low sequencing depth misclassifying cytotoxic T cells as NK, since the NK rule requires
`CD3E` to be undetected.

**Not supported.** OP35 and OP19 have *lower* median genes (1,245 and 1,441 against OP5's 1,463)
and NK shares of 1.2% and 0.1%. OP13 has the *highest* median genes of all 16 (3,256) and the
second-highest NK share (5.8%). There is no depth-to-NK relationship in either direction. OP5 is an
outlier sample, not an artefact of the marker rule's depth sensitivity. Recorded as a failed
hypothesis rather than left standing as an explanation.

## 10.6 A cohort asymmetry that affects comparability

**Every cell passed the feature floor** — `n_cells_pass` equals `n_barcodes_file` for all 16
patients, with median genes from 1,245 to 3,256. The published merged matrix is already
author-QC'd, so the 200-gene floor is inert here. GSE139324's counts went through Cell Ranger
filtering *plus* that floor; GSE182227's went through the authors' own QC. **Absolute counts are
therefore not directly comparable between the two cohorts.** Within-cohort arm contrasts, which is
what both gates test, are unaffected.

## 10.7 Power: what actually survives

Exact two-sided Mann-Whitney, α = 0.05, 40,000 simulations. `d` is a standardised difference in the
per-patient pseudobulk statistic.

| Contrast | n | Smallest attainable p | d=0.8 | d=1.0 | d=1.5 |
|---|---|---|---|---|---|
| GSE139324, nominal | 18 v 8 | 1.28e-06 | 0.41 | 0.58 | 0.90 |
| GSE139324, myeloid survivors | **17 v 4** | 3.34e-04 | 0.23 | 0.33 | 0.64 |
| GSE182227, myeloid survivors | **5 v 7** | 2.53e-03 | 0.22 | 0.32 | 0.60 |
| GSE182227, all patients | 5 v 11 | 4.58e-04 | 0.23 | 0.34 | 0.66 |

`STAGE0.md` §4's power table described the first row. **The rows that exist after the audit are the
middle two**, and both sit near **0.33 power for a large (d = 1.0) effect** — roughly a one-in-three
chance of detecting it. The two cohorts converge on the same figure for opposite reasons: in
GSE139324 the HPV+ arm collapses to 4 patients, in GSE182227 the HPV− arm was only ever 5.

**`STAGE0.md` §4 is superseded by this table.** No Stage 2 test may cite the 18 v 8 figures.

## 10.8 The pre-registered predictions of D-5

| Prediction, written before the matrix was read | Outcome |
|---|---|
| "ASC counts expected **lower** than GSE139324's; G0.2 predicted to fail" | **Half wrong.** G0.2 did fail — but on *counts*, ASCs are far **higher**: medians 162 (HPV−) and 118 (HPV+) against 15 and 22 in GSE139324 |
| "**If G0.3 passes anywhere in this cohort, it passes for mono/mac**" | **CONFIRMED.** Mono/mac 5/5 and 7/11, ahead of every other type by a wide margin |

The ASC error: I reasoned that unsorted whole tumour dilutes immune cells relative to a CD45+ sort,
and ignored that these libraries are 2–5× larger (2,274–7,078 cells against roughly 1,300–2,000).
A smaller *fraction* of a much larger library is a larger *count*. The criterion is written on
counts, so the fraction was the wrong quantity to reason about. Logged as `CHANGELOG.md` D-6.

## 10.9 Stop-the-line trace, both cohorts

The earliest stage this originates from is the Stage 0 cohort inventory. Both available HNSCC
single-cell cohorts are structurally unable to support the design:

- **GSE139324** has adequate patients (18 v 8) but HPV is perfectly collinear with subsite (§3.5,
  Fisher p = 1.22e-05), and the HPV+ arm's myeloid compartment collapses because oropharyngeal
  tissue is lymphoid — leaving 17 v 4.
- **GSE182227** holds subsite constant, which is what was needed, but has only 5 HPV− patients, and
  introduces its own confounds in CD45 sorting and chemistry (§3.3). Its myeloid arm leaves 5 v 7.

Neither is repairable by analysis choices. The common cause is that **HPV+ HNSCC is oropharyngeal
and HPV− HNSCC is not**, which is a fact about the disease, not about these datasets. Any cohort
assembled from real HNSCC patients will carry it. Prior outputs remain trustworthy; nothing in
Stage 0 is contradicted, and §3.5 is strengthened twice over.

## 10.10 What the data do support

Stated so the negative result is not mistaken for nothing:

1. **A methodological finding with two-cohort support plus a non-malignant control:** apparent
   HPV-associated myeloid depletion in HNSCC single-cell data is an artefact of anatomical subsite.
   Evidence — GSE139324's confounded gap (376 vs 118 cells), its healthy tonsils (B:myeloid 52.05
   against 0.16 in blood), and GSE182227's matched null (8.07% vs 7.80%). This is defensible and it
   is a caution other people reusing these cohorts would want.
2. **A candidate, not a result:** B-cell enrichment in HPV+ oropharyngeal tumours, 0.72% vs 5.69%
   overall but 0.72% vs 2.02% with the sorted patients removed, ranges overlapping. Needs a cohort
   where sorting is not confounded with HPV.
3. **Nothing about FcγR balance or Fc glycosylation machinery.** Those objectives have no powered
   test in either cohort. The `FUT8` sub-analysis stays **NOT EVALUABLE** as G0.2's failure branch
   requires.

## 10.11 Change control

`CHANGELOG.md` **D-6** (D-5's ASC-count prediction falsified; the mattering prediction confirmed).
**No threshold was altered in either cohort.** The GSE182227 counts were fixed in D-5 before the
matrix was read, and `scripts/evaluate_gate1.py` hard-codes them.

---

# Part 3 — GSE226620 (added 2026-12-12)

**Verdict: `FAIL` → `STOP`. Third cohort, third failure — but for a third, different reason,
and that is what makes it worth having run.**

## 11.1 What was audited

20 gene-expression samples, **14 HPV+ / 6 HPV−**, all oropharyngeal, all pre-treatment
(PMID 38857913), whole tumour with no immune sort. `GSE226620_RAW.tar` downloaded at
**908,851,200 B** — matching the size measured before download — sha256
`1acc9bb072e63428a801edd9e370dde7611489d1fc20765a59e0221cf9160c40`, hashed **before** extraction
to `data/raw/gse226620/PROVENANCE.sha256`. 60 data files extracted = 20 × 3; `features.tsv.gz`
is 3-column with **60,675** rows. Per D-11, `features` was copied to `genes` so the audited
script ran byte-identical.

## 11.2 Gate result, against thresholds frozen before the download

**G0.2 NOT MET.** HPV− **2 of 6** reach ≥20 ASC (needed 5). HPV+ 12 of 14 **MET** (needed 11).

**G0.3 NOT MET for all four cell types:**

| Type | HPV− | HPV+ | median cells (−/+) |
|---|---|---|---|
| MONO_MAC | 3/6 (50%) | 9/14 (64%) | 113 / 378 |
| NK | 1/6 (17%) | 2/14 (14%) | 171 / 95 |
| ASC | 2/6 (33%) | 4/14 (29%) | 15 / 71 |
| B | 3/6 (50%) | 9/14 (64%) | 120 / 999 |

No cell type meets G0.3 in both arms. The pre-registered **5 of 6 / 11 of 14** were computed by
the evaluator from the frozen ≥75%-per-arm rule and were not touched after the output appeared.

## 11.3 The substantive finding: a 42-fold batch effect on myeloid recovery

The sample titles split into two groups of exactly ten — `HPV01`–`HPV10` and `P18`–`P32` — and
**that split, not HPV status, determines whether a patient has recoverable myeloid cells.**

| | n | median cells passing | median MONO_MAC | median B | median NK |
|---|---|---|---|---|---|
| `HPV01`–`HPV10` | 10 | 4,282 | **18** | 110 | 138 |
| `P18`–`P32` | 10 | 10,394 | **785** | 1,072 | 60 |

```
MONO_MAC, HPVxx:  0,  4,  8, 12, 17, 20, 61, 64, 137, 303
MONO_MAC, Pxx:  113,124,378,442,785,785,985,1684,3031,3544
```

- **Myeloid count by batch: exact Mann-Whitney p = 0.00013**, a 42-fold median difference.
- **Myeloid count by HPV status: p = 0.397** (medians 87 v 258). Nothing.
- **G0.3 myeloid pass by batch: 2 of 10 in `HPVxx`, 10 of 10 in `Pxx`.**

So G0.3's myeloid failure here is a **batch effect**, and HPV status explains none of it. Note the
ranges overlap (`HPVxx` max 303, `Pxx` min 113), so this is a strong shift, not a hard partition.

**Anatomy cannot explain it.** All 20 samples are oropharyngeal, so the GSE139324 mechanism
(§2.2) is held constant by design. This is a genuinely separate cause.

### Why the `Pxx` batch still cannot rescue the cohort

`Pxx` alone would pass G0.3 for myeloid at 10 of 10. But it contains **8 HPV+ and only 2 HPV−**,
so it supports no HPV contrast at all. The batch that has the cells has no comparison group, and
the batch with a comparison group has no cells.

## 11.4 A data trap: the stated 3′/5′ split is not recoverable from the metadata

`!Series_overall_design` states "10 samples were sequenced from 5'end and the other 10 from 3'
end". The 10/10 batch structure found above matches that description exactly, which makes
chemistry the obvious candidate cause.

**But GEO does not say which samples are which.** Every one of `library_strategy`,
`library_selection`, `instrument_model`, `extract_protocol_ch1`, `data_processing` and
`description` is **byte-identical across all 20 samples**, and no per-sample 5′/3′ assignment
appears anywhere in the records.

**Therefore: the batch effect is established; attributing it to chemistry is inference.** It
could equally be processing date, dissociation batch, or the two patient series being separate
collections. The honest statement is "a batch effect aligned with a 10/10 naming split that
matches the stated chemistry split". **Any analysis needing chemistry as a covariate cannot use
this cohort**, because the covariate was never deposited.

## 11.5 What three cohorts now show together

| Cohort | Myeloid G0.3 | Explanation found |
|---|---|---|
| GSE139324 | 17/18 and 4/8 | **Anatomy.** Healthy tonsil yields 5–31 myeloid cells, the same range as the failing HPV+ tonsillar tumours (§2.2) |
| GSE182227 | 5/5 and 7/11 | **Nothing, once anatomy is constant** — myeloid share 8.07% v 7.80% (§10.5) |
| GSE226620 | 3/6 and 9/14 | **Batch**, 42-fold, p = 0.00013; HPV p = 0.397 (§11.3) |

**In all three cohorts, myeloid recoverability is governed by a technical or anatomical design
factor, and in none of them does HPV status explain it.** Three independent datasets, three
different confounds, one consistent conclusion. That is a methodological result about
myeloid/FcγR analysis in HNSCC single-cell data, and it is now the project's best-supported
claim.

## 11.6 Effect on the project

**None on the re-scoped primary analysis.** `STAGE0_RESCOPE.md` rests on the within-patient
paired comparison in GSE139324, which needs no other cohort. GSE226620 has no blood and could
never have contributed to it.

**The tumour-only pooled contrast is now dead.** It would have been 11 v 25 at 0.55 power
(d = 0.8) and 0.22 at measured effect sizes; with GSE226620 failing its gate, and its usable
batch carrying 8 v 2, there is no defensible pooled tumour design left. Open item 2 of
`STAGE0_REENTRY.md` is **closed: NOT USABLE.**
