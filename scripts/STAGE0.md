# Stage 0 — Verification, re-scoping and provenance lock

**Project:** cell-type-resolved Fcγ receptor balance in HPV-associated and HPV-independent head
and neck squamous cell carcinoma, with a bounded sub-analysis of core-fucosylation machinery in
antibody-secreting cells.

**Purpose:** nothing in this project may rest on the proposal text, on recall, or on the design
conversation. Every number that will appear in the final writeup is traced to a primary source
before any analysis runs. This stage produces no results — it produces the right to start.

**Status:** `GO-WITH-CHANGES`, dated 2026-12-10. The changes are not cosmetic: the project's
primary objective has moved. See §5.

---

## 0. Gate 0 criteria, written before the stage runs

Criteria are split into two kinds, and the kinds are never mixed in a verdict. A *data criterion*
can fail because the data are inadequate. A *reporting duty* can only fail because the writeup was
sloppy. A stage that passed only its reporting duties has established nothing about the biology.

### Data criteria — these can fail

- **G0.1** — Every row of the fact table is `VERIFIED`, `CORRECTED` or `STRUCK`. No row may be
  `ASSUMED` or remain `TO-VERIFY` at exit.
- **G0.2 — ASC recoverability.** Counted in the per-sample matrices **as GEO distributes them**
  (see the scope limit in §3.4), using the marker definition fixed in §3.2, the number of
  antibody-secreting cells per patient must reach
  **≥ 20 ASCs in ≥ 6 of 8 HPV+ and ≥ 14 of 18 HPV− GSE139324 TIL samples**.
  Pre-registered consequence of failure: the fucosylation sub-analysis (Objective 1-restricted) is
  **reported as not evaluable**, not as a null result, and the project proceeds on FcγR alone.
- **G0.3 — FcγR detectability.** For each evaluated cell type, per patient, ≥ **100 cells of that
  type** and a non-zero detection rate for `FCGR2A`, `FCGR2B` and `FCGR3A`, in ≥ **75% of patients
  in each HPV arm**. Failure for a given cell type removes that cell type from the primary
  analysis; failure for all of them is a `STOP`.

  **Amended 2026-12-10, see `CHANGELOG.md` D-1.** As originally written this criterion named
  "monocytes, macrophages and NK cells" as three separate types. The Stage 1 audit measures **one
  myeloid compartment** (`MONO_MAC`), because separating tumour monocytes from macrophages is a
  clustering task that a detection-based counting audit cannot do reliably. The split moves to
  Stage 2 with its own thresholds. This weakens G0.3 — a combined compartment can only be larger
  than either part — and the weakening is logged as such, with its predicted direction, in D-1.
  **Nothing at Stage 1 may claim monocytes as distinct from macrophages.**
- **G0.4 — Confound structure.** The crosstab of HPV status against anatomical subsite
  (GSE139324) and against sorting fraction × chemistry (GSE182227) must not be perfectly
  collinear. If any cell of a crosstab is empty such that HPV status cannot be separated from the
  technical or anatomical factor, the affected comparison is re-scoped in writing before use.
- **G0.5** — Every data source either returns a live, hashable file, or is marked unavailable and
  its dependent stage is re-scoped in writing.

### Reporting duties — these cannot fail on the data

- **R0.1** — Every effect estimate in every stage carries an interval, never a bare point estimate.
- **R0.2** — Minimum detectable effect is stated alongside every non-significant result.
- **R0.3** — Any transcript-level finding about glycosylation machinery is reported with the
  mechanism caveat of §2.1 attached in the same sentence, not deferred to a limitations section.

### Verdict

- **G0.6** — Written `GO` / `GO-WITH-CHANGES` / `STOP` with reasons. See §5.

---

## 1. Fact table — claims requiring verification

Status values: `VERIFIED` (checked against a primary source during this stage, with the measured
value recorded), `CORRECTED` (proposal was wrong), `TO-VERIFY` (must be closed before exit),
`STRUCK` (removed from the project).

### 1.1 Cohort structure

| # | Claim | Status | Measured value / route |
|---|---|---|---|
| 1 | GSE139324 holds 18 HPV− and 8 HPV+ HNSCC patients | **VERIFIED** | GEO GSM metadata parsed 2026-12-10: 26 TIL samples, `hpv_status` = 18 `HPV_negative` / 8 `HPV_positive`. Identical split across 26 HNSCC PBMC samples |
| 2 | GSE139324 holds 131,224 immune cells | **VERIFIED (series-level)** | Series summary. Per-sample counts not yet derived — comes from the §3 probe, mean ≈ 2,083 cells/sample across 63 samples |
| 3 | GSE139324 includes paired blood and tumour | **VERIFIED** | Sample titles `HNSCC_<n>_PBMC` / `HNSCC_<n>_TIL` for n = 1–26, plus 6 HD PBMC and 5 HD tonsil |
| 4 | GSE139324 is CD45+-sorted | **VERIFIED** | Series summary: "peripheral and intra-tumoral CD45+ immune populations". **Consequence:** no malignant or stromal reference compartment in this cohort |
| 5 | GSE182227 holds 70,970 cells | **VERIFIED** | `GSE182227_barcodes.txt.gz`, 70,970 lines, downloaded and counted |
| 6 | GSE182227 holds 11 HPV+ and 5 HPV− tumours | **VERIFIED** | Series summary and per-GSM `hpv status` = `HPV+` / `HPV-`. 16 distinct patients recovered from barcode prefixes |
| 7 | GSE182227 published Puram et al., *Nature Genetics*, 2023 | **VERIFIED** | PMID 37012457. Puram SV … Tirosh I, *Nat Genet* 2023;**55(4):640–650**, epub 2023-04-03, doi `10.1038/s41588-023-01357-3`. The proposal was right; the GEO pdat of 2022/11/30 is the deposit date, not publication |
| 8 | GSE208653 spans normal → HSIL → cancer in 9 samples | **VERIFIED** | 9 samples, GPL24676, MTX/TSV. ~2–3 samples per lesion state |
| 9 | GSE171894 has 4 patients, 2 per group, processed data only | **VERIFIED** | 4 samples, GPL16791, supplementary files TXT only |

### 1.2 Reference datasets

| # | Claim | Status | Measured value / route |
|---|---|---|---|
| 10 | Zenodo 14848069 is open and holds HPV systems-serology features | **VERIFIED** | CC-BY-4.0, open. **One file only:** `NCOMMS-24-64334A HPV collated antibody feature data.xlsx`, 135,550 bytes. Fiji cohort, NCT02276521 |
| 11 | Zenodo 14848092 holds the analysis code | **VERIFIED** | 5 files: 3 × `.R`, 2 × `.m` (MATLAB). Reproducing it requires MATLAB — **not in the project environment** |
| 12 | PXD070591 is intact-IgG Fc glycoproteomics | **VERIFIED, with a scope correction** | Human **and mouse**. **3 files total: 1 RAW, 1 SEARCH, 1 EXPERIMENTAL DESIGN.** Instrument 6545XT Q-TOF. This is not a cohort — it is one experiment's raw output |
| 13 | Azzam et al. is *Nat Commun* 2026, online Dec 2025 | **CORRECTED** | PMID 41387437. Azzam T … Sundberg EJ, *Nat Commun* **2025**;17(1):383, epub **2025-12-12**, doi `10.1038/s41467-025-67070-3`. The proposal's year is wrong: it is a **2025** paper. PRIDE was right |
| 14 | PXD083619 covers 187 participants, total and antigen-specific IgG | **VERIFIED** | n = 187, human only, 18 files (6 RAW, 11 OTHER, 1 SEARCH). Bruker QTOF. van Oostveen, *J Autoimmun* 2026;164:103623 |
| 15 | Neither glycoproteomic dataset is HPV-specific | **VERIFIED** | Confirmed from both PRIDE records. They are methodological references only and may never be used as HPV comparison groups |

### 1.3 Analysis-critical technical facts

| # | Claim | Status | Measured value / route |
|---|---|---|---|
| 16 | All target genes are present in the feature space | **VERIFIED** | `GSE182227_genes.txt.gz`, 33,701 features. All of `FUT8`, `B4GALT1`, `ST6GAL1`, `MGAT1`, `MGAT2`, `MGAT3`, `MAN2A1`, `MAN2A2`, `FCGR1A`, `FCGR2A`, `FCGR2B`, `FCGR3A`, `FCGR3B` present, plus `MZB1`, `JCHAIN`, `PRDM1`, `XBP1`, `SDC1`, `IGHG1` |
| 17 | Gene symbols can be matched by substring | **CORRECTED — trap** | The feature space also contains `B4GALT1-AS1`, `FUT8-AS1`, `MGAT3-AS1`. **Any substring or regex match silently captures antisense transcripts.** All gene selection must be exact-match on the symbol |
| 18 | GSE182227 is distributed per-sample | **CORRECTED** | It is **one merged 540 MB matrix** (`GSE182227_OPSCC.mtx.gz`) plus barcodes and genes. Sample identity is recoverable only from the barcode prefix, format `OP10_AAACCCAAGAACGTGC-1` |
| 19 | GSE182227 samples are comparable to one another | **CORRECTED — confound** | Mixed design: unsorted, `CD45P`-sorted, `norm` (tumour margin), `BOT`, `LN` (metastatic node), and mixed 3′/5′ chemistry. Per-prefix cell counts range **126 (OP35LN) to 7,078 (OP10)** |
| 20 | GSE139324 is distributed per-sample | **VERIFIED** | `GSE139324_RAW.tar`, 569,436,160 bytes, with per-GSM `barcodes.tsv.gz` / `genes.tsv.gz` / `matrix.mtx.gz` triplets. Individual GSMs are separately fetchable |
| 21 | HPV status is machine-readable in both cohorts | **VERIFIED, keys differ** | GSE139324: `hpv_status: HPV_negative` / `HPV_positive`. GSE182227: `hpv status: HPV+` / `HPV-` (space in key, different values). **Two parsers, not one** |
| 22 | GEO distributes raw/unfiltered droplet matrices | **CORRECTED — material** | GSE139324 ships Cell Ranger **filtered** output. `GSM4138111_HNSCC_1_TIL` is 33,694 × **1,298**, median 1,640 genes/cell. A true unfiltered audit would require FASTQ reprocessing from SRA — out of scope. G0.2 reworded accordingly; consequences in §3.4 |
| 23 | GSE139324 `genes.tsv` holds bare symbols | **CORRECTED** | Two columns, no header: Ensembl ID then symbol. **Symbols are column 2.** Symbols also contain duplicates, which must be summed, not de-duplicated by first occurrence |
| 24 | `FCGR3B` is informative in these cohorts | **STRUCK** | Detection ≈ 0.000–0.023 in every cell type (§3.4). Neutrophil-restricted, and neutrophils are absent from CD45+-sorted cryopreserved material by protocol. Removed from the FcγR panel |
| 25 | `MGAT3` is analysable at single-cell level | **STRUCK from testing** | Detected in **1.3%** of ASCs (§3.4). Reported as below the detection floor; no differential test is run on it |
| 26 | GSE139324 anatomical subsite is recoverable | **VERIFIED — obtained 2026-12-10** | Not in GEO metadata (only `tissue`, `disease state`, `hpv_status` across all 63 samples) and not in the paper body (every subsite term appears only in its reference list). It **is** in Cillo et al. Table S1 = `NIHMS1569417-supplement-3.xlsx`, sha256 `a2052821397a98ecf7b7e7d5d3e3d7dbca25d9be68fe2ea272009bca5dafa4dc`, 43,694 B, retrieved via browser (PMC serves a reCAPTCHA to command-line clients; Europe PMC reports the article not open access). 38 rows × 10 columns: `Patient Identifier`, `Tumor p16 status`, `Tumor site`, `Pathologic Stage`, `Pathological Node`, `Sex`, `Race`, `Age`, `Tobacco Use`, `Alcohol Use`. Measured crosstab in §3.5 |
| 27 | Table S1 patient IDs join to GEO sample names | **VERIFIED — exact** | Identifiers are literally `HNSCC_1` … `HNSCC_26` plus `HD_1`–`HD_6` and `HD_tonsil1`–`5`. Join on the first two underscore fields of the GEO title: **26 of 26 matched, none orphaned on either side** |
| 28 | The two HPV calls agree | **VERIFIED — 26/26** | Table S1 `Tumor p16 status` (p16+/p16−) versus GEO `hpv_status`: **zero discordant patients**. Two independent annotations of the same cohort agree completely, so the HPV label is not a weak point of this project |
| 29 | Table S1 `Tumor site` values are clean strings | **CORRECTED — parsing traps** | Free text, not a controlled vocabulary. Contains the typo **`Mandable`** (mandible) and inconsistent values elsewhere in the sheet (`Occassional`/`Occasional`). Seven HPV− and one HPV+ patient are recorded as unqualified **`Tongue`**, which conventionally means oral tongue but in a p16+ case may be an under-specified base of tongue. Stage classification is also inconsistently cased (`T4A`/`N2C` vs `T4`/`N2c`). Any grouping must be done on normalised strings against an explicit site map, never on raw values |

---

## 2. The re-scope, and why it is mandatory

### 2.1 The proposal's primary objective rests on a falsified inference

Objective 1 as proposed reads glycosylation-machinery transcripts in B and antibody-secreting
cells and interprets them as indexing IgG Fc glycan processing. The proposal is careful to say
transcripts are not glycans. That caveat is necessary but not sufficient, because the *reason to
measure the transcripts at all* is the assumption that they track glycan output. Four primary
sources test that assumption directly:

| Source | Finding | Consequence |
|---|---|---|
| Falck et al., *Cell Commun Signal* 2025, PMID 39962487 | Site- and subclass-specific immunoglobulin glycoform differences **despite equal glycoenzyme expression** | The core inference fails in the directly analogous system |
| PMID 38097893, *Immunology* 2024 | IgG-Fc glycosylation across individual RhD-specific B-cell clones is regulated "at clonal rather than clonotypic level" | Fc glycan control is not a population-level transcriptional programme — the only thing pseudobulk can see |
| PMID 32445838, *J Allergy Clin Immunol* 2020 | IgG Fc sialylation is set during the germinal-centre reaction and shifts with adjuvant | Regulation is extrinsic to the secreting cell's own enzyme levels |
| PMID 41325522, *PNAS* 2025 | Endothelial cells sialylate IgG within the FcRn recycling pathway | A sialylation route entirely downstream of secretion |

For `ST6GAL1` and `B4GALT1` this is close to disqualifying: whatever difference exists between
HPV+ and HPV− B cells, no interpretation is available. **Core fucosylation is the one survivor** —
`FUT8` acts intracellularly on the nascent glycan, with no established extrinsic route — and even
there Falck applies.

An objective whose result cannot fail for the reason intended answers nothing. This is the same
error pattern logged for the HPV-HLA project's G3.1, G3.7 and G4.1, caught here before a threshold
was fixed rather than after.

### 2.2 The cells required for Objective 1 were expected to be scarce — superseded by §3.4

> **Withdrawn as the primary risk.** The reasoning below was the design-time expectation. The
> validation run in §3.4 measured 80 ASCs in a single sample and the concern does not survive it.
> Retained in the record because it drove the G0.2 threshold, and because the thresholds it
> motivated are not being moved.

GSE139324 is CD45+-sorted at a mean ≈ 2,083 cells per sample. Antibody-secreting cells typically
run 0.5–3% of CD45+ in HNSCC, implying roughly **10–60 ASCs per patient** — across only 8 HPV+
patients. For a low-expressed transcript such as `MGAT3`, a per-patient pseudobulk built on 10–60
cells is not an estimate.

This is structurally the same trap as the neutrophil-recovery constraint: absence or sparsity in a
processed object is a protocol property, not a biological observation. It is therefore resolved
**empirically, before any biology is designed on top** — that is G0.2, and the audit script in
`scripts/g02_g03_recoverability_audit.R` is the first thing executed in this project.

### 2.3 What the data can support instead

Fcγ receptor expression is measured in abundant cell types. Monocytes, macrophages and NK cells
are present in the hundreds to thousands per patient in CD45+-sorted tumour data. The
activating-to-inhibitory balance (`FCGR2A`, `FCGR3A` against `FCGR2B`) is a quantity read directly
off the transcripts, with no transcript-to-glycan inference anywhere in the chain.

GSE139324's paired PBMC arm additionally permits a question the proposal does not ask: **is the
FcγR shift tumour-local or systemic?** Each patient is their own blood control. The novelty search
in §4 found no prior work on this.

---

## 3. Source availability probe and measured cohort structure

### 3.1 Sources

| Source | Needed for | Access, verified 2026-12-10 |
|---|---|---|
| GSE139324 RAW tar | Discovery, all stages | Live. 569,436,160 B. Per-GSM triplets separately fetchable |
| GSE139324 GSM metadata | HPV status, site, pairing | Live, parsed |
| GSE182227 merged mtx | Replication | Live. 540 MB. Barcodes (317 KB) and genes (127 KB) already downloaded |
| GSE208653 | Exploratory only | Live, 9 samples |
| GSE171894 | **STRUCK** — see §4.2 | Live, but inferentially unusable |
| Zenodo 14848069 | Descriptive reference | Live, open, single 135 KB xlsx |
| PXD070591 / PXD083619 | Methodological reference | Live. Raw mass-spec only; no reanalysis planned or possible in-scope |

### 3.2 Marker definitions, fixed now so G0.2 cannot be tuned after the fact

- **Antibody-secreting cell:** `MZB1`+ `XBP1`+ `JCHAIN`+ with `PRDM1` or `SDC1` detected, and
  `MS4A1`/`CD19` low. Counted on the **unfiltered** matrix with permissive feature thresholds.
- **B cell:** `MS4A1`+ `CD79A`+, `MZB1` low.
- **Monocyte/macrophage:** `LYZ`+ `CD68`+ / `CD14`+ or `FCGR3A`+ non-classical split recorded
  separately, since `FCGR3A` is both a marker and an outcome here — **the outcome genes are never
  used to define the cell types they are measured in.**
- **NK:** `NKG7`+ `GNLY`+ `KLRD1`+, `CD3E`−.

### 3.3 Measured per-prefix cell counts, GSE182227

Recovered from barcode prefixes. Patient-level totals must be summed across a patient's fractions
before use.

> **CORRECTED 2026-12-11 — see `CHANGELOG.md` D-4.** This paragraph originally read "margin/`norm`,
> `BOT` and `LN` samples are **excluded from the primary tumour comparison**". That was wrong.
> **`BOT` is base of tongue — OP35's primary tumour.** GEO labels OP35's three samples
> `OP35-tumor`, `OP35-LN`, `OP35-normal`, and there is **no bare `OP35` prefix** in the barcode
> file, so `OP35BOT` is the tumour. The rule as written would have deleted one HPV+ patient's
> tumour while keeping their adjacent normal and lymph node.
>
> **The rule is now tissue-based, taken from the GEO record** (`data/raw/GSE182227_gsm_metadata.txt`):
> keep `tissue: tumor`; exclude `adjacent normal tissue` and `metastatic lymph node`. In prefix
> terms: keep `OP35BOT`, exclude `OP33norm`, `OP34norm`, `OP35norm`, `OP35LN`.

**Per-patient HPV status, measured 2026-12-11** from `!Sample_characteristics_ch1 = hpv status:`.
Consistent across every fraction of every patient; **16 patients, 11 HPV+ / 5 HPV−**, which confirms
fact #17.

| HPV+ (11) | OP4, OP5, OP6, OP9, OP13, OP14, OP17, OP20, OP33, OP34, OP35 |
|---|---|
| **HPV− (5)** | **OP8, OP10, OP12, OP16, OP19** |

**Two further confounds in this cohort, found in the same metadata and not previously recorded:**

1. **CD45 sorting is confounded with HPV status.** Every patient with separate CD45+/CD45− fractions
   is HPV+ (OP4, OP6, OP9, OP14 — 4 of 11). **All 5 HPV− patients are single unsorted libraries.**
   So an HPV contrast on this cohort also contrasts sorted-and-recombined against unsorted tissue.
2. **Chemistry is confounded with HPV status.** The only 5′ libraries are OP9-CD45+ and OP14-CD45+,
   both HPV+. **No HPV− patient has a 5′ library.**

Neither is separable by design, both are smaller in scope than the subsite confound of §3.5, and
both must appear in the limitations of any GSE182227 result. GSE182227 remains the only
subsite-controlled cohort — that is why it was promoted — but it is not a clean cohort.

| Prefix | Cells | Prefix | Cells | Prefix | Cells |
|---|---|---|---|---|---|
| OP10 | 7,078 | OP5 | 2,664 | OP17 | 1,163 |
| OP8 | 6,964 | OP4 | 2,543 | OP13 | 744 |
| OP12 | 6,911 | OP9GEX | 2,502 | OP35norm | 635 |
| OP33 | 6,800 | OP4CD45P | 2,463 | OP33norm | 412 |
| OP20 | 6,187 | OP19 | 2,274 | OP35BOT | 406 |
| OP9 | 4,029 | OP14CD45P | 1,961 | OP35LN | 126 |
| OP34 | 4,006 | OP6CD45P | 1,795 | | |
| OP34norm | 3,226 | OP6 | 1,474 | | |
| OP16 | 3,330 | OP14 | 1,277 | | |

OP13 at 744 cells will not support per-cell-type pseudobulk for three cell types. Record it, do not
drop it silently.

### 3.4 Script validation run — disclosed, because it was seen before the gate

`scripts/g02_g03_recoverability_audit.R` was validated against one real sample before handover,
per the standing rule that a parser is tested on the actual file locally first. That run produced
real numbers, so they are recorded here rather than left as undisclosed prior knowledge. **No
threshold in §0 was changed after seeing them.**

`GSM4138111_HNSCC_1_TIL` (HPV-negative), filtered matrix, 1,298 cells, median 1,640 genes/cell:

| Cell type | n | `FCGR1A` | `FCGR2A` | `FCGR2B` | `FCGR3A` | `FCGR3B` |
|---|---|---|---|---|---|---|
| Mono/mac | 309 | 0.184 | 0.498 | 0.239 | 0.489 | 0.023 |
| NK | **22** | 0.045 | 0.227 | 0.182 | **0.636** | 0.000 |
| ASC | **80** | 0.113 | 0.250 | **0.425** | 0.275 | 0.000 |
| B | 79 | 0.013 | 0.063 | 0.241 | 0.051 | 0.000 |

Glycosylation genes in ASCs: `MGAT1` 0.787, `ST6GAL1` 0.487, `MGAT2` 0.475, `FUT8` 0.412,
`B4GALT1` 0.263, `MAN2A1` 0.263, `MAN2A2` 0.100, `MGAT3` **0.013**.

**Why this is evidence the script is correct, not just that it ran.** The pattern is the one the
biology requires and the script was not written to produce: `FCGR3A` peaks in NK cells,
`FCGR2B` — the B-lineage inhibitory receptor — peaks in B cells and ASCs, `FCGR2A`/`FCGR3A` peak in
monocytes/macrophages, and `FCGR3B` is absent everywhere. A marker- or indexing error would not
reproduce that ordering.

**Predictions recorded before the full run, so the gate can falsify them:**

1. **G0.2 will likely PASS.** 80 ASCs in a single sample is well above the pre-registered ≥ 20, and
   far above the 10–60 estimated during design. ASCs are RNA-rich and are preferentially retained
   by Cell Ranger cell-calling, so the §2.2 concern — inherited from the neutrophil-recovery
   constraint — **does not transfer to this population.** The design was pessimistic here; the
   measurement says so.
2. **G0.3 is at risk for NK cells specifically.** 22 NK cells is well below the pre-registered
   ≥ 100. If this holds across samples, NK drops out of the primary analysis and the ADCC arm of
   the activating/inhibitory argument is weakened to monocytes/macrophages only. The threshold
   stays at 100.
3. **Mono/mac will pass G0.3 comfortably.** 309 cells with 0.49 detection for both `FCGR2A` and
   `FCGR3A`.

If the full run contradicts prediction 1 or 3, the earliest stage the discrepancy could originate
from is the marker definition in §3.2, and it is traced there rather than patched downstream.

### 3.5 G0.4 first half, measured: HPV status is not separable from subsite

Computed by `scripts/g04_subsite_crosstab.py`, output in `results/stage0/g04_subsite_crosstab.txt`.
Metadata only; no expression data is read.

| Subsite | HPV− | HPV+ |
|---|---|---|
| Tongue (unqualified) | 7 | 1 |
| Base of tongue | 0 | 4 |
| Tonsil | 0 | 3 |
| Floor of mouth | 3 | 0 |
| Buccal mucosa | 2 | 0 |
| Oral cavity | 2 | 0 |
| Larynx | 1 | 0 |
| Lower gum | 1 | 0 |
| Mandable *(sic)* | 1 | 0 |
| Supraglottis | 1 | 0 |

Collapsed on the axis that matters:

| | HPV− | HPV+ |
|---|---|---|
| **Oropharynx** (base of tongue, tonsil) | **0** | 7 |
| **Non-oropharynx** | 18 | 1 |

Fisher exact, two-sided: **p = 1.22 × 10⁻⁵**.

**There is not one HPV-negative oropharyngeal patient in the cohort.** The single HPV+
non-oropharyngeal case is `HNSCC_23`, recorded as unqualified `Tongue`, which may itself be an
under-specified base of tongue (fact #29) — if it is, the separation is *perfect*.

**G0.4 first half: FAIL, and worse than "unmeasured".** A zero cell means no statistical
adjustment is possible: there is no overlap to adjust over. Covariate adjustment, stratification
and matching all require HPV+ and HPV− patients at the same subsite, and the cohort contains none.
The discovery cohort's HPV contrast is, in the data, a comparison of **oropharyngeal HPV+ tumours
against oral-cavity and laryngeal HPV− tumours**. That is how it is reported.

This is the designed-for failure mode, not a surprise: §0's pre-registered consequence was written
before the file was opened and fires unchanged. What the measurement adds is that the confounding
is **total rather than partial**, which is what forces the change in cohort roles below.

---

## 4. Power, measured before the fact

> **SUPERSEDED 2026-12-11 by `STAGE1_CHECKPOINT.md` §10.7.** The table below assumes every patient
> contributes to every cell-type contrast. The Stage 1 audit measured that they do not. After
> restricting to patients with ≥ 100 myeloid cells the real sample sizes are **17 v 4** in
> GSE139324 and **5 v 7** in GSE182227, and power for a large (d = 1.0) effect falls to **0.33 and
> 0.32** from the 0.58 and 0.39 below. **No Stage 2 test may cite the figures in this table.** They
> are kept only to show what was believed at Gate 0.

Exact two-sided Mann-Whitney, α = 0.05. "Min achievable p" is the smallest p the design can
produce under perfect group separation — a hard ceiling on what the cohort can ever show.

| Comparison | n | Min achievable p | Power d=0.8 | d=1.0 | d=1.5 | Survives BH over ~50 tests? |
|---|---|---|---|---|---|---|
| GSE139324 TIL | 18 vs 8 | 1.3 × 10⁻⁶ | 0.41 | 0.58 | 0.90 | Yes |
| GSE182227 tumour | 5 vs 11 | 4.6 × 10⁻⁴ | 0.27 | 0.39 | 0.71 | Yes, narrowly |
| GSE208653 per state | ~4 vs 5 | 1.6 × 10⁻² | 0.12 | 0.18 | 0.37 | No |
| GSE171894 | 2 vs 2 | **0.33** | 0.00 | 0.00 | 0.00 | **No — at any effect size** |

### 4.1 Consequences, pre-registered

- The discovery cohort is adequately powered only for **large** effects (d ≥ 1.5 at 90%). Every
  null result carries its minimum detectable effect (R0.2). A null here is not evidence of absence.
- The replication cohort can reach significance but is powered at 0.39 for d = 1.0. **Replication
  is assessed on effect direction and magnitude consistency, not on a second p-value.** Cells are
  never pooled across cohorts and never treated as independent replicates.
- **Read with §3.5 and mandated change 9:** the better-powered cohort is the confounded one. The
  cohort that can separate HPV from subsite is the one powered at 0.39. No reweighting fixes this;
  it is a property of which patients exist in public data, and it bounds what the project can
  conclude.
- Multiple testing is controlled across the full pre-declared gene × cell-type grid, declared
  before the first test is run, not across whatever subset survives.

### 4.2 GSE171894 is struck

Its best attainable p-value is 0.33. No configuration of the data can produce a significant
result, so including it can only add an apparent third cohort that carries no inferential weight.
It may be inspected for effect direction and reported as such, explicitly labelled as having zero
power. It is not a validation cohort.

### 4.3 Novelty, as measured

PubMed queries run 2026-12-10:

| Query | Hits | Relevant |
|---|---|---|
| HPV ∩ IgG ∩ glycosylation/glycan/fucosylation | **1** | None — the single hit is vaccine VLP titres (PMID 31452045) |
| single-cell ∩ glycosyltransferase ∩ tumour ∩ B/plasma cell | **2** | None in HPV; colorectal and glioma |
| HPV ∩ FCGR/Fcγ receptor ∩ head and neck | 8 | None addresses cell-type-resolved FcγR balance by HPV status |
| HPV ∩ head and neck ∩ B/plasma cell ∩ single-cell | 15 | Immune-landscape work; none on FcγR balance or glycosylation machinery |

The intersection is genuinely unoccupied. Note honestly that part of the reason is §2.1 — some of
the vacancy is a field avoiding a weak inference, not an oversight. The FcγR question does not
share that problem.

---

## 5. GATE 0 VERDICT — `GO-WITH-CHANGES`

Dated 2026-12-10, assessed against the criteria as written in §0.

| Criterion | Verdict | Basis |
|---|---|---|
| G0.1 — fact table resolved | **PASS** | All **29** rows VERIFIED, CORRECTED or STRUCK. No row remains `TO-VERIFY`. Three items closed at this gate: #7 confirmed the proposal correct, #13 corrected its year, #26–29 obtained and measured the subsite annotation |
| G0.2 — ASC recoverability | **NOT YET MEASURED, one sample seen** | Audit script written and validated on `GSM4138111` (§3.4). Full run pending. **Blocking for the fucosylation sub-analysis only** |
| G0.3 — FcγR detectability | **NOT YET MEASURED, one sample seen** | Same script and sample. Blocking for the primary objective. NK cells already flagged at risk (§3.4 prediction 2) |
| G0.4 — confound structure | **FAIL, measured, re-scoped** | §3.5: zero HPV− oropharyngeal patients in GSE139324, Fisher p = 1.22 × 10⁻⁵ → contrasts reported as HPV-and-subsite confounded, no adjustment possible. GSE182227 composition claims withdrawn (fact #19) but it is subsite-homogeneous, so it becomes the controlled test (mandated change 9). Both consequences pre-registered; no threshold moved |
| G0.5 — sources live or re-scoped | **PASS** | All eight accessions live and hashable; GSE171894 struck in writing (§4.2) |
| R0.1–R0.3 | Reporting duties | Carried into every downstream stage; not evidence about the biology |

### Why not a full GO

G0.2 and G0.3 are unmeasured, and they are the criteria that decide whether the project has a
primary analysis at all. Stage 1 is the audit and nothing else.

G0.4 has failed on its first half and partly failed on its second, and both re-scopes are mandated
rather than deferred:

1. **GSE139324 — site × HPV: measured, and it fails completely.** Table S1 was obtained and the
   crosstab computed (§3.5). **Zero HPV− oropharyngeal patients**, 7 of 8 HPV+ oropharyngeal,
   Fisher p = 1.22 × 10⁻⁵. A zero cell means no adjustment, stratification or matching is
   available — those all need HPV+ and HPV− patients at a shared subsite and the cohort has none.
   **Every GSE139324 HPV contrast is reported as HPV-and-subsite confounded, in the result
   sentence itself**, not in a limitations section. The pre-registered consequence fires unchanged;
   what the measurement adds is that the confounding is total, not partial.
2. **GSE182227 — sorting × chemistry × HPV.** Mixed CD45+-sorted, unsorted, 3′ and 5′ samples
   (fact #19). **Cell-composition claims are withdrawn from this cohort entirely.** Per-cell-type
   expression is retained, since sorting changes which cells are captured, not what a captured
   macrophage expresses. Composition in GSE139324 is also CD45+-conditioned and is reported as
   proportion-of-immune, never proportion-of-tumour.

### Why not a STOP

The primary objective's inputs are confirmed present and adequately powered for large effects.
Every gene required is in both feature spaces. Both cohorts' HPV labels are machine-readable.
Nothing unresolved blocks the critical path; the open items affect interpretation scope and the
secondary sub-analysis, not feasibility.

### Changes mandated by this gate

1. **Primary objective replaced.** The project's primary analysis is the cell-type-resolved
   activating-to-inhibitory FcγR landscape by HPV status, with GSE139324's paired blood arm used
   to separate tumour-local from systemic shifts. Forced by §2.1 and §2.2.
2. **Glycosylation objective demoted and restricted** to `FUT8` in antibody-secreting cells,
   conditional on G0.2, reported as not evaluable if G0.2 fails. `ST6GAL1` and `B4GALT1` are
   descriptive only and may never be interpreted as indexing glycan output (R0.3).
3. **Objective 3 reclassified** from a computational objective to a structured literature synthesis
   plus a descriptive summary of the Fiji serology table. It is not numbered alongside the
   analytical objectives. The Fiji cohort is prophylactic vaccination in Fijian girls and shares no
   biology with tumour immunity beyond the virus name; it is never used as a control or comparison
   group for the tumour cohorts.
4. **Title changed** to reflect the FcγR landscape rather than glycosylation reprogramming. The
   current proposal title promises a result the data cannot deliver.
5. **GSE171894 struck** as a validation cohort (§4.2).
6. **Exact gene-symbol matching enforced** project-wide (fact #17), reading symbols from column 2
   of `genes.tsv` and summing duplicated symbols (fact #23).
7. **`FCGR3B` and `MGAT3` removed from the testing panel** (facts #24, #25). Both are reported as
   below the detection floor with their measured rates, never as null results.
8. **The §2.2 ASC-scarcity concern is withdrawn as the primary risk** on the strength of §3.4,
   pending the full G0.2 run. The binding constraint on the fucosylation sub-analysis is now the
   §2.1 inference problem, not cell recovery.
9. **Cohort roles inverted — the consequence of §3.5, and the most important change at this gate.**

   GSE139324 is the better-powered cohort (18 vs 8; 90% power at d = 1.5) but its HPV contrast is
   **totally confounded with subsite**. GSE182227 is weaker-powered (11 vs 5; 39% at d = 1.0) but
   is **entirely oropharyngeal** — the series profiles "11 HPV-positive and 5 HPV-negative
   oropharyngeal tumors" — so subsite is held constant by construction. It is therefore **the only
   cohort in this project in which an HPV effect can be distinguished from an anatomical one.**

   The roles swap accordingly:

   | Cohort | Was | Is now |
   |---|---|---|
   | GSE139324 | Discovery; primary inference | Discovery of candidates, and the **confounded** cohort. Well powered, but no clean HPV claim comes from it alone |
   | GSE182227 | Replication | **The subsite-controlled test.** Any claim specifically about HPV must survive here, underpowered as it is |

   **The triangulation this permits, stated now so it is not invented later.** The two cohorts have
   *different* confounding structures, not merely different sizes. A subsite-driven effect would
   appear in GSE139324 and vanish in GSE182227; an HPV-driven effect should appear in both.
   Agreement across them is therefore more informative than either alone, and is the strongest
   inference this project can support. Disagreement is reported as evidence the signal is
   anatomical, **not** as a failed replication.

   What this forecloses: no claim of the form "HPV-associated tumours differ in X" rests on
   GSE139324 alone, however small its p-value. The honest alternatives are a well-powered
   confounded statement or an underpowered clean one, and the writeup says which it is every time.

10. **Anatomy decision — LOCKED 2026-12-10: head and neck.** The project is HNSCC. GSE208653 and
   the cervical literature may be cited for context, and GSE208653 may be inspected for whether
   the FcγR pattern looks similar across cervical lesion progression, but **no cervical claim is
   made and no cervical cohort enters the primary or replication analysis.** Conclusions are
   restricted to HPV-associated head and neck tumour immunity.

### Open items

**Closed at this gate:**

1. ~~Fact #7 — GSE182227 journal and year.~~ **Closed, proposal confirmed correct:** Puram et al.,
   *Nat Genet* 2023;55(4):640–650, doi `10.1038/s41588-023-01357-3`.
2. ~~Fact #13 — Azzam et al. volume and year.~~ **Closed, proposal corrected:** it is a **2025**
   paper, *Nat Commun* 2025;17(1):383, doi `10.1038/s41467-025-67070-3`. Any writeup citing it as
   2026 is wrong.

3. ~~GSE139324 per-patient anatomical subsite.~~ **Closed 2026-12-10.** Table S1 obtained via
   browser and joined 26/26 (facts #26–29). Outcome: HPV status is **not separable** from subsite
   (§3.5). Consequence applied, cohort roles inverted (mandated change 9).

**Nothing remains open.** All 29 fact rows are resolved and every Gate 0 criterion has either
passed, failed with its pre-registered consequence applied, or is scheduled for Stage 1 with its
threshold already fixed.

---

## 6. Stage 1 scope

Stage 1 is the G0.2/G0.3/G0.4 audit and produces no biology. Deliverables:

- Per-patient counts of ASCs, B cells, monocytes/macrophages and NK cells in both cohorts, from
  the matrices as GEO distributes them (Cell Ranger filtered — fact #22, scope limit in §3.4).
- Per-patient, per-cell-type detection rate for `FCGR1A`, `FCGR2A`, `FCGR2B`, `FCGR3A`. `FCGR3B`
  is still *computed* and reported so the struck-gene decision (fact #24) is auditable, but no
  test is run on it.
- HPV × sorting × chemistry crosstab for GSE182227. The **HPV × subsite crosstab is already done**
  at Gate 0 (§3.5) — subsite was obtained and the criterion resolved, so Stage 1 does not repeat it.
- The subsite sensitivity analysis of §6.1, reported as an effect-magnitude ratio with intervals.
- A Level 3 checkpoint report in the nine-part format, with a `PASS` / `PASS WITH CAUTION` /
  `HOLD` / `FAIL` verdict against the §0 thresholds as written. Template:
  `STAGE1_CHECKPOINT_TEMPLATE.md`, whose §8 carries the measured-outcome → verdict mapping, fixed
  before the audit runs so the verdict is not a judgement made after seeing the numbers.

Inputs already built at Gate 0, so Stage 1 does not rebuild them:
`results/stage0/patient_metadata.tsv` (26 patients × 13 fields, join key `patient`, produced by
`scripts/make_patient_metadata.py`) and `results/stage0/g04_subsite_crosstab.txt`.

No threshold in §0 is moved after the audit is seen. If a measurement provably did not compute the
pre-registered quantity, it is repaired — with the admissible range and the predicted direction of
change stated before re-measuring.

### 6.1 Subsite sensitivity analysis — specified before it is run

**Purpose.** §3.5 showed the HPV contrast in GSE139324 cannot be separated from subsite. This asks
the adjacent question that *is* answerable: **do FcγR genes vary with anatomical subsite at all,
within a fixed HPV status?** If they do, the discovery cohort's HPV result is uninterpretable on
its own terms rather than merely caveated.

**Design.** HPV− arm only (n = 18), so HPV status is held constant and any difference is
anatomical by construction. Cell types and genes exactly as in the primary analysis; patient-level
pseudobulk; no new genes introduced.

| Contrast | n | Min achievable two-sided p | Power d=1.0 | d=1.5 |
|---|---|---|---|---|
| **Primary:** Tongue vs other oral-cavity HPV− (larynx and supraglottis excluded) | 7 v 9 | 1.75 × 10⁻⁴ | 0.40 | 0.73 |
| **Secondary:** Tongue vs all other HPV− | 7 v 11 | 6.28 × 10⁻⁵ | 0.45 | 0.79 |
| *(reference — the confounded HPV contrast)* | 18 v 8 | 1.28 × 10⁻⁶ | 0.58 | 0.90 |

The primary contrast is anatomically coherent; the secondary buys power by folding in 2 laryngeal
patients, which is a different anatomical axis, so it is secondary and reported as such.

**The output that matters is not a p-value.** It is the **ratio of effect magnitudes**: the subsite
effect within HPV−, against the HPV effect, per gene and cell type, both with intervals. If the
subsite effect is of comparable magnitude to the HPV effect, the HPV contrast carries no
information about the virus whatever its p-value. That comparison is the deliverable.

**Interpretation is asymmetric, and this is pre-registered because it is the trap.**

- A subsite effect **detected** → the GSE139324 HPV contrast is reported as uninterpretable for
  that gene and cell type, not merely confounded. The claim moves entirely to GSE182227.
- A subsite effect **not detected** → **this is not reassurance and may never be written as
  "subsite was checked and does not matter."** Power is 0.40–0.45 at d = 1.0: the contrast is
  roughly as underpowered as the thing it is auditing. A null is consistent with a real subsite
  effect of the same size as the HPV effect we are trying to attribute.

**The structural limitation, stated now.** The confounded axis in §3.5 is **oral cavity versus
oropharynx**. Within the HPV− arm there are *no* oropharyngeal patients, so this analysis cannot
test that axis — it tests tongue versus other oral subsites instead. It is therefore a **proxy**:
evidence that these genes are subsite-sensitive in general, not an estimate of the specific
contrast that confounds the HPV comparison. A null says nothing about the oral-versus-oropharynx
axis specifically.

**One exploratory extension, explicitly not a correction.** The oral-versus-oropharynx axis *is*
estimable within HPV− status, but only across cohorts: GSE139324's 18 HPV− non-oropharyngeal
tumours against GSE182227's 5 HPV− oropharyngeal tumours. That comparison confounds subsite with
cohort, protocol, chemistry and sorting simultaneously, so it is reported as exploratory with all
four confounds named, and **is never used to adjust, calibrate or correct any primary result.**
