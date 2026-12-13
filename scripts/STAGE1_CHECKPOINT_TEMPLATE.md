# Stage 1 — Level 3 checkpoint report (template)

**Gate:** single-cell dataset validation and cell-type recoverability, criteria G0.2 / G0.3 / G0.4
as frozen in `STAGE0.md` §0.

**How this template is used.** Every `<FILL: …>` is replaced with a measured value taken from a
real run, pasted in full. Nothing is filled from recollection or from a narrated summary of a run —
per the standing audit rule, claims are checked against printed data, not against an earlier
description of it. Sections 1, 6 and the thresholds in 4 and 8 are **pre-filled and frozen**: they
were written before the audit ran and are not edited afterwards. If a threshold looks wrong once
the data are in, that observation goes in section 5, and the threshold still stands.

**Inputs this report is built from:**

| Input | Produced by | Status |
|---|---|---|
| `results/stage1/g02_g03_audit_gse139324.tsv` | `scripts/g02_g03_recoverability_audit.R` | `<FILL: run date, or NOT RUN>` |
| `results/stage0/patient_metadata.tsv` | `scripts/make_patient_metadata.py` | built at Gate 0, 26 patients |
| `results/stage0/g04_subsite_crosstab.txt` | `scripts/g04_subsite_crosstab.py` | built at Gate 0 |
| sha256 of `GSE139324_RAW.tar` | `scripts/stage1_fetch.sh` | `<FILL: sha256>` |
| sha256 of `GSE182227_OPSCC.mtx.gz` | `scripts/stage1_fetch.sh` | `<FILL: sha256>` |

---

## 1. What we intended to establish

*Pre-filled and frozen.*

Whether the cells this project's primary analysis depends on are present in the public data in
sufficient numbers per patient to support patient-level pseudobulk, and whether the Fcγ receptor
genes are detectable in those cells. Specifically:

- **G0.2** — are antibody-secreting cells recoverable at **≥ 20 ASCs in ≥ 6 of 8 HPV+ and ≥ 14 of
  18 HPV− GSE139324 TIL samples**? This decides whether the restricted `FUT8` sub-analysis is
  evaluable at all.
- **G0.3** — for each of monocytes/macrophages and NK cells, are there **≥ 100 cells per patient
  with non-zero detection of `FCGR2A`, `FCGR2B` and `FCGR3A` in ≥ 75% of patients in each HPV
  arm**? This decides whether the primary analysis has a substrate.
- **G0.4** — the confound structure. **Already resolved at Gate 0** (`STAGE0.md` §3.5): HPV status
  is not separable from subsite in GSE139324. Stage 1 adds only the GSE182227 sorting × chemistry
  crosstab and the §6.1 subsite sensitivity analysis.

This stage produces counts and detection rates. **It produces no biology.** No differential test
between HPV groups is run here, and no statement about HPV is made from it.

---

## 2. What we actually established

`<FILL: two or three sentences, plainly. What the numbers show, including whichever of the three
pre-registered predictions in STAGE0.md §3.4 were confirmed or falsified. If a criterion failed,
say so here rather than deferring it to section 8.>`

---

## 3. Evidence

### 3.1 Per-sample cell-type counts, GSE139324 TIL

*Paste the real table. HPV status and subsite from `patient_metadata.tsv`.*

| Sample | HPV | sens_group | cells pass | median genes | ASC | B | Mono/mac | NK |
|---|---|---|---|---|---|---|---|---|
| `<FILL>` | | | | | | | | |

**Totals:** `<FILL: n samples; ASC median and range per arm; Mono/mac median and range; NK median
and range>`

### 3.2 FcγR detection rate by cell type

| Cell type | n patients ≥100 cells | `FCGR1A` | `FCGR2A` | `FCGR2B` | `FCGR3A` | `FCGR3B` |
|---|---|---|---|---|---|---|
| Mono/mac | `<FILL>` | | | | | |
| NK | `<FILL>` | | | | | |
| ASC | `<FILL>` | | | | | |
| B | `<FILL>` | | | | | |

`FCGR3B` is struck from testing (`STAGE0.md` fact #24) but is still computed and reported here so
the decision stays auditable.

### 3.3 Glycosylation genes in ASCs

| Gene | Detection rate, median across patients | Analysable? |
|---|---|---|
| `FUT8` | `<FILL>` | |
| `MGAT1` | `<FILL>` | |
| `MGAT2` | `<FILL>` | |
| `MAN2A1` | `<FILL>` | |
| `MAN2A2` | `<FILL>` | |
| `B4GALT1` | `<FILL>` | descriptive only — R0.3 |
| `ST6GAL1` | `<FILL>` | descriptive only — R0.3 |
| `MGAT3` | `<FILL>` | struck, fact #25 |

### 3.4 GSE182227 structure

`<FILL: patient-level cell totals after summing fractions; the sorting × chemistry × HPV crosstab;
which samples were excluded as margin/norm/BOT/LN and the per-patient totals that remain>`

### 3.5 Subsite sensitivity analysis (§6.1)

`<FILL: tongue(7) vs other_oral(9) effect per gene and cell type, with intervals, beside the
magnitude of the HPV contrast for the same gene and cell type. Report the RATIO. Do not report
this as a p-value alone.>`

---

## 4. Sanity checks performed

Each check is **either** a data check that can fail **or** a reporting duty that cannot. They are
labelled, and a stage that passed only its reporting duties has established nothing.

| # | Check | Kind | Result |
|---|---|---|---|
| 1 | Matrix dims match `genes` × `barcodes` for every GSM; script aborts otherwise | data | `<FILL>` |
| 2 | Gene symbols read from **column 2**, duplicates summed (facts #17, #23) | data | `<FILL>` |
| 3 | No antisense transcript (`*-AS1`) entered any gene set | data | `<FILL>` |
| 4 | Every outcome gene excluded from the marker set defining its own cell type | data | `<FILL>` |
| 5 | Cell-type counts biologically ordered: `FCGR3A` highest in NK, `FCGR2B` highest in B/ASC, `FCGR3B` ≈ 0 everywhere | data | `<FILL>` |
| 6 | 26 TIL + 26 PBMC + 11 HD samples present; HPV split 18/8 (`STAGE0.md` fact #1) | data | `<FILL>` |
| 7 | sha256 of both raw archives recorded | data | `<FILL>` |
| 8 | Patient is the statistical unit everywhere; no cell-level test run | reporting duty | `<FILL>` |
| 9 | R0.1 — every estimate carries an interval | reporting duty | `<FILL>` |
| 10 | R0.2 — every null carries its minimum detectable effect | reporting duty | `<FILL>` |
| 11 | R0.3 — glycosylation results carry the §2.1 caveat in the same sentence | reporting duty | `<FILL>` |

Check 5 is the one that catches a marker or indexing error, because the expected ordering is not
something the script was written to produce. It held on the single validation sample
(`STAGE0.md` §3.4); confirm it holds across the cohort.

---

## 5. Potential problems

`<FILL: or "none identified". Anything biologically implausible, technically inconsistent,
unexpectedly empty or unexpectedly enormous. A threshold that now looks badly chosen goes here —
it is recorded, not moved.>`

---

## 6. Upstream assumptions that matter

*Pre-filled and frozen.*

1. **GEO ships Cell Ranger filtered matrices** (fact #22). Cells discarded at cell-calling are
   unrecoverable without FASTQ reprocessing. This is believed to matter little for ASCs, which are
   RNA-rich and preferentially retained, and that belief is what G0.2 tests.
2. **The CD45+ sort in GSE139324** fixes the denominator. All composition figures are
   proportion-of-immune, never proportion-of-tumour.
3. **HPV labels are sound** — Table S1 p16 and GEO `hpv_status` agree on 26/26 patients (fact #28).
   If a downstream result looks HPV-driven, mislabelling is not a candidate explanation.
4. **HPV is inseparable from subsite in GSE139324** (§3.5, zero HPV− oropharyngeal patients). No
   count or detection rate measured in Stage 1 changes this, and nothing in Stage 1 may be read as
   relieving it.
5. **The marker definitions of §3.2 are crude by design** — detection-based, not clustered. They
   are a floor on recoverability, not a cell-type annotation. Stage 2 replaces them.

---

## 7. Downstream consequences

`<FILL: which later stages are unblocked, which are re-scoped, which are cut. State explicitly:>`

- Does the restricted `FUT8` sub-analysis proceed, or is it **reported as not evaluable**?
- Does NK survive as a cell type, or does the ADCC arm narrow to monocytes/macrophages alone?
- Which patients are excluded for insufficient cells, and does any exclusion change the 18/8 or
  11/5 split enough to require the power table in `STAGE0.md` §4 to be recomputed? **If any arm
  loses a patient, §4 is recomputed and the new minimum detectable effects are recorded before
  Stage 2 begins.**

---

## 8. Verdict

`<FILL: PASS / PASS WITH CAUTION / HOLD / FAIL>`

The verdict follows this table, which was written before the audit ran. It is not a judgement made
after seeing the numbers.

| Measured outcome | Verdict |
|---|---|
| G0.2 met, G0.3 met for mono/mac **and** NK | **PASS** |
| G0.2 met, G0.3 met for mono/mac only | **PASS WITH CAUTION** — NK dropped, ADCC arm narrowed, recorded in §7 |
| G0.2 **not** met, G0.3 met for at least mono/mac | **PASS WITH CAUTION** — `FUT8` sub-analysis reported **not evaluable**, never as a null result |
| G0.3 not met for mono/mac, **but met for NK or ASC** | **HOLD** — the primary analysis has no myeloid substrate in the discovery cohort. Do not proceed; reconsider whether GSE182227 alone can carry it |
| G0.3 not met for mono/mac **and** not met for NK **and** not met for ASC | **FAIL** — `STOP` per `STAGE0.md` §0 |
| Any check 1–7 in §4 fails | **HOLD** regardless of counts — fix and re-run before any verdict |

**Never auto-proceed after `HOLD` or `FAIL`.** On either, apply the stop-the-line rule: identify
the earliest stage the problem could originate from, trace upstream dependencies, decide whether
prior outputs are still trustworthy, re-run the minimum necessary upstream work, re-establish this
checkpoint, and only then continue.

---

## 9. Why

`<FILL: the reasoning, tied to the specific numbers in section 3 and the table in section 8. Name
the measurement that decided it. If the verdict is PASS WITH CAUTION, say exactly what the caution
is and what it forbids downstream.>`

---

## Change control

Any deviation from the frozen Stage 0 spec discovered or introduced here gets a `CHANGELOG.md`
entry recording what was wrong, how it was found, and what changed as a result. Corrections are
appended; the error stays in the record and is not silently overwritten.
