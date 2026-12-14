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

**`FCGR2B` transcript abundance is far higher in tumour myeloid cells.** Holding marker profile
constant, the increase persists at **6.46-fold in 21 of 21 patients** within the monocyte-like
stratum (Stage 9), against 9.18-fold unstratified. Defining cell states **once on a common reference pooled
across all 52 samples** (Stage 9c), so states are directly comparable between compartments, the
increase holds in both: **4.32-fold in monocyte-like cells (19/20 patients) and 7.36-fold in
macrophage-like cells (20/20)**. The compositional shift is real — tumour myeloid cells are more
macrophage-like — **but `FCGR2B` rises within each state separately, so a shift in their proportions cannot
explain it.** Coarse composition is ruled out rather than composition in general: finer differences
in activation or differentiation state between tumour and blood cells remain possible, and this
stays a single-cohort, transcript-level finding. No compositional fraction is claimed: these fold changes come from different cell
subsets and are not a decomposition.
`FCGR2B` expression in HNSCC tumour myeloid cells is already described in the literature; what is
added here is a paired within-patient quantification. We compared each patient against themselves
across the two compartments. `FCGR2B` runs **9.18-fold higher in tumour myeloid cells than in that
same patient's blood**, in all 21 patients (p = 9.5 × 10⁻⁷). The activating receptors barely move,
and they disagree with each other. `FCGR2A` is up 1.8-fold, `FCGR3A` down 1.6-fold, `FCGR1A` flat.

The transcriptional pattern is consistent with a greater inhibitory FcγR contribution in tumour
myeloid cells. Protein abundance and receptor function are not established by this work. We predicted
this before looking, from published work showing that tumour-associated macrophages are
FcγRIIb-bright under hypoxia. It also matters in practice. FcγRIIb-high macrophages clear
antibody-coated tumour cells poorly, which bears on why antibody-dependent mechanisms underperform
here.

**HPV status does not explain myeloid recoverability, and the data cannot establish whether it
shifts the FcγR landscape.** This is the second finding. Across four independent cohorts
it is also the firmer one. Whether you can recover myeloid cells from an HNSCC tumour at all comes
down to study design rather than biology:

| Cohort | What drives myeloid recovery |
|---|---|
| GSE139324 | Anatomical subsite. Healthy tonsil yields the same 5–31 myeloid cells as the "collapsing" HPV+ tonsillar tumours |
| GSE182227 | Nothing, once subsite is held constant (8.1% vs 7.8%) |
| GSE226620 | Library batch. A 42-fold difference at p = 0.0001, while HPV gives p = 0.40 |
| GSE309368 | Sequencing depth, which spans a 4,000-fold range across samples |

Published HPV-versus-HPV myeloid comparisons in HNSCC are therefore reading subsite, batch and
depth. Check recoverability before attempting one.

**The original HPV comparison needs about 250 patients.** Run between patients, it gave a null
bounded at d = 1.3, while the real effects sit at d ≤ 0.37. Reaching 80% power would take 250 to
285 patients. Every HNSCC single-cell cohort with HPV annotation, combined, comes to 60.

The within-patient design is what rescued the project. The same genes in the same patients showed
nothing when we compared patients to each other. `FCGR2B` moves nine-fold within a patient and is
invisible between them.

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
exploratory.** Throughout, the project distinguishes **transcript abundance** (measured here) from
**protein abundance**, **glycan composition** and **FcγR function** — none of which this work
establishes. `CHANGELOG.md` records 28 deviations. Several are errors we made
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
