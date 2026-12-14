# Fcγ receptor balance in head and neck squamous cell carcinoma

## The question

Antibody-based cancer therapies work through Fcγ receptors on myeloid cells. The activating receptors are `FCGR1A`, `FCGR2A` and `FCGR3A`, and they drive phagocytosis and killing. There is
one inhibitory receptor, `FCGR2B`, and it blocks them. Which way the balance tips should decide
whether an antibody does anything useful.

We asked how that balance is set in HNSCC. We also asked whether HPV status shifts it, since HPV
is a strong predictor of both survival and immunotherapy response.

## What we set out to do

Measure activating and inhibitory FcγR expression in myeloid cells from HNSCC patients using
public single-cell RNA-seq, compare HPV-positive against HPV-negative disease, and establish
whether the balance differs.

## What we found

### The tumour flips the Fcγ receptor balance toward inhibition

We compared **each patient against themselves**: tumour myeloid cells against their own circulating
myeloid cells, in 21 paired patients.

| Receptor | Role | Change in tumour | Patients |
|---|---|---|---|
| **`FCGR2B`** | **inhibitory** | **9.18× up** | **21 / 21** |
| `FCGR2A` | activating | 1.8× up | 20 / 21 |
| `FCGR3A` | activating | 1.6× **down** | 5 / 21 |
| `FCGR1A` | activating | flat | 12 / 21 |

For `FCGR2B`, p = 9.5 × 10⁻⁷, which is the floor value for this design. **The one brake rises
nine-fold in every patient. The three accelerators move less than two-fold, and they contradict
each other.**

We predicted this before looking. Published work shows that tumour-associated macrophages are
FcγRIIb-bright under hypoxia. The configuration also matters clinically. Macrophages with high
FcγRIIb clear antibody-coated tumour cells poorly, and that bears on why antibody-dependent
mechanisms underperform in this disease.

### It is not just a different mix of cells

Tumours contain macrophages and blood contains monocytes. The result might simply restate that.
**It does not.** We defined cell states once, on a common reference pooled across all 52 samples,
so the same definition applies on both sides:

| Shared cell state | `FCGR2B` in tumour | Patients |
|---|---|---|
| monocyte-like | **4.32× up** | 19 / 20 |
| macrophage-like | **7.36× up** | **20 / 20** |

The mixture shift is real. Tumour myeloid cells genuinely are more macrophage-like. **But
`FCGR2B` rises inside each state separately, and a change in proportions cannot produce that.**
Three progressively stricter versions of this control all agree.

*Bounds.* Coarse composition is excluded, not composition in general. Finer differences in
activation or differentiation state remain possible. This is transcript abundance only, so protein
and receptor function are untested, and it rests on one cohort. `FCGR2B` in HNSCC tumour myeloid
cells is already in the literature. What is new is the paired within-patient quantification, and
that it survives within shared cell states.

### Published HPV comparisons of HNSCC myeloid cells are reading study design

We looked at four independent cohorts. Whether you can recover myeloid cells from an HNSCC tumour
turns out to depend on how the study was built, never on HPV status:

| Cohort | What actually drives myeloid recovery |
|---|---|
| GSE139324 | **Anatomy.** Healthy tonsil yields the same 5 to 31 myeloid cells as the "collapsing" HPV+ tonsillar tumours |
| GSE182227 | **Nothing**, once subsite is held constant: 8.1% vs 7.8% |
| GSE226620 | **Batch.** 42-fold difference at p = 0.0001, while HPV gives p = 0.40 |
| GSE309368 | **Depth.** A 4,000-fold range across samples |

Four datasets, four technical causes, and HPV explains none of them. **Anyone planning an
HPV-stratified myeloid analysis here should audit recoverability first.** We also put a number on
the original question. Detecting the HPV effect would need about **250 patients**. Every HNSCC
single-cell cohort with HPV annotation, combined, comes to 60.

### Why the within-patient design mattered

The same genes in the same patients showed nothing when we compared patients to each other. That
null was bounded at d = 1.3, while the real effects sit at d ≤ 0.37. `FCGR2B` moves nine-fold
**within** a patient and is invisible **between** them. The design was the limiting factor, not the
data.

## Open questions

**Replication.** The `FCGR2B` result rests on one cohort. We tried to replicate it in GSE309368,
which has 8 paired oral-cavity patients. The recoverability gate returned 4 usable pairs against a
pre-registered floor of 6, so we ran no test. A second cohort needs cell-called matrices with
comparable depth in blood and tumour.

**Protein and function.** These are transcripts. Whether surface FcγRIIb rises in step, and
whether phagocytic capacity falls with it, needs flow cytometry and functional assays.

**Whether the shift is HPV-dependent.** Four HPV-positive patients had complete pairs, which
settles nothing. Oral cavity cancer is almost entirely HPV-negative, so a replication there would
answer this without needing an HPV contrast.

**Glycan processing.** One enzyme, `MAN2A1`, is 1.57-fold lower in tumour myeloid cells in 20 of
21 patients. `MGAT1` and `B4GALT1` do not move substantively, so there is no coherent multi-enzyme
shift. Five of the eight enzymes cannot be tested at all, `FUT8` among them, and `FUT8` is the
strongest determinant of FcγRIIIa-mediated killing. Nothing here speaks to **IgG** Fc
glycosylation: those glycans are made by plasma cells, which no cohort here recovers, and reading
them needs mass spectrometry.

**Which glycosylation genes can carry a claim.** `GLYCAN_EVIDENCE_MATRIX.md` scores sixteen genes
on biochemical function, the Fc glycan feature each can affect, and whether we can actually measure
it here. It demotes two genes this project had already reported: `MGAT4A` and `MGAT5` build tri- and
tetra-antennary structures, and IgG Fc glycans are overwhelmingly biantennary, so their variation
across B-cell states says little about Fc. `IKZF1`, `RUNX1` and `RUNX3` came from association
studies and have no enzymatic step, so they generate hypotheses and nothing more. What survives:
`FUT8`, `B4GALT1`, `ST6GAL1`, `MGAT1`, `MAN2A1` and the two Golgi sugar transporters.

**Antibody-secreting cells.** In samples annotated as plasma cells from HPV+ HNSCC (GSE149327, bulk RNA-seq; the frozen identity
gate failed on `SDC1`, though `XBP1`, `MZB1` and `PRDM1` support secretory identity),
the enzymes single-cell data could not reach are measured properly. `FUT8` and `ST6GAL1` are
abundant in every sample. The pattern runs against expectation: on the Fc-relevant gene panel `B4GALT1`, `ST6GAL1` and
`MAN2A1` are lower in ASCs while `MGAT1` is higher. What this means for IgG glycan structures is unknown. Four samples
per cell state means no statistics, and transcript is still not glycan.

**`FCGR3A` itself.** It is detected in more tumour myeloid cells while contributing less
expression. The high-expressing blood cells carry a clean non-classical monocyte signature
(`MS4A7`, `LST1`, `CDKN1C`, `TCF7L2` up, `S100A8/9` down). They form a continuum rather than a
separable population, so what drives the fall is unresolved.

## How the work is organised

Stages 1 to 7 each have a pre-registration frozen before their data was touched, and a checkpoint
reporting what came back, pass or fail. **Stage 8 has no separate pre-registration and is labelled
exploratory.** Throughout, the project distinguishes **transcript abundance**, which is measured
here, from **protein abundance**, **glycan composition** and **FcγR function**. None of those three
is established by this work. `CHANGELOG.md` records 28 deviations. Several are errors we made
and corrected, each stating first which way it moved the result. Thresholds are hard-coded in the
scripts rather than passed as arguments, so they cannot drift.

```
STAGE0*.md            scoping, cohort selection, re-scoping after failures
STAGE1_CHECKPOINT.md  recoverability audits, three cohorts, all FAIL
STAGE2_BLOOD_*.md     between-patient HPV test in blood, bounded null
STAGE3_PAIRED_*.md    within-patient compartment test, the FCGR2B result
STAGE4_PERCELL_*.md   FCGR3A follow-up, indeterminate
STAGE5_REPLICATION_*  replication attempt, not evaluable
STAGE6_GLYCO_*.md     glycan-processing enzymes, one signal
STAGE7_ASC_*.md       enzymes in antibody-secreting cells, descriptive
STAGE8_WNT3_*.md      WNT3-B4GALT1 cross-dataset check, inconclusive (exploratory)
GLYCAN_EVIDENCE_MATRIX.md  which genes can carry a glycan claim
scripts/              extraction, classification, frozen tests
```

Raw data is not redistributed here. Accessions and fetch commands are in the checkpoints.

**Data:** GSE139324, GSE182227, GSE226620, GSE309368 (GEO). Cell classification, QC floors and
pseudobulk recipe are identical across every stage.
