# Stage 7 — glycosylation machinery in HPV-specific antibody-secreting cells

**Frozen 2026-12-14.** What existed when written: the GEO record for GSE149327, and counts for
**one** sample (GSM4497820, tumour ASC) read to confirm file format and gene coverage. No
cross-sample comparison and no group summary existed.

## 0. This stage is DESCRIPTIVE. It runs no hypothesis test, and here is why

GSE149327 contains **15 bulk RNA-seq libraries** of sorted B-cell populations from HPV+ HNSCC:

| State | Tumour | Metastatic LN | Influenza PBMC | total |
|---|---|---|---|---|
| Antibody-secreting cells | TIL1, TIL2 | LN1, LN2 | 1 | **5** |
| Germinal-centre B cells | TIL1, TIL2 | LN1, LN2 | — | **4** |
| Activated B cells | TIL1, TIL2 | LN1, LN2 | 1 | **5** |
| Naive B cells | — | LN1 | — | **1** |

**Four sites per cell state. At n = 4 the smallest attainable two-sided Wilcoxon signed-rank
p is 0.125.** No arrangement of this data can produce a significant result, so **no p-value will
be computed and none may be quoted.** Reporting one would be theatre.

This is the same wall that made Stage 5 `NOT EVALUABLE`. The difference is that there the question
required a test; here the useful content does not.

**What this stage is for:** measuring the glycosylation machinery in the cells that actually make
IgG. Stage 6 could only reach three of eight enzymes because single-cell dropout floored the rest
(`FUT8` 0.028 detection, `ST6GAL1` 0.053, `MGAT3` 0.000). **Bulk RNA-seq of sorted plasma cells
removes that limit** — in the one sample inspected, `FUT8` has 1,176 counts and `ST6GAL1` 10,662
in a 20.5M library. The gap Stage 6 reported as not evaluable becomes measurable.

## 1. What is reported

Per sample, per gene: **counts, CPM, and log2(CPM+1)**. Grouped by cell state and by site, with
**every individual value shown** — 4 samples per group means medians hide more than they convey.

**Panel A, glycosylation machinery:** `FUT8`, `B4GALT1`, `B4GALT2`, `ST6GAL1`, `MGAT1`, `MGAT2`,
`MGAT3`, `MGAT4A`, `MGAT5`, `MAN2A1`, `MAN2A2`, plus the nucleotide-sugar transporters `SLC35A2`
and `SLC35C1`. Ensembl IDs resolved from the Ensembl REST API, not from memory, and recorded in
the script.

**Panel B, regulators nominated by IgG-glycosylation GWAS:** `IKZF1`, `RUNX1`, `RUNX3`. These come
from published glycan GWAS and network studies; this stage asks only whether they are expressed
and how expression differs by cell state. **It cannot test whether they regulate anything.**

**Panel C, identity controls:** `PRDM1`, `XBP1`, `MZB1`, `SDC1`. ASC samples must show these high
or the sort is not what the metadata claims. This is the stage's one pass/fail check.

## 2. Pre-registered expectations

Stated so the description is falsifiable in direction even without statistics.

1. **ASCs show higher glycosylation-machinery expression than GC and activated B cells.** Plasma
   cells carry an expanded secretory apparatus; if the enzymes do not track that, the premise of
   linking B-cell state to glycan output is wrong.
2. **Identity controls separate cleanly.** `XBP1`, `MZB1`, `PRDM1`, `SDC1` high in ASC, low in GC
   and activated. If they do not, stop and report the sort as unverified.
3. **`FUT8` and `ST6GAL1` are measurable in all ASC samples** (> 100 counts), which is the whole
   justification for this stage. If they are not, the stage adds nothing over Stage 6 and says so.
4. **No direction is predicted between tumour and metastatic lymph node.** Two sites each.

## 3. Forbidden

- **Any p-value, significance claim, or "trend toward significance".** §0.
- **Any claim that these cells' transcripts explain the Stage 3 `FCGR2B` result.** The two are
  separate measurements in separate cohorts and separate cells.
- **Any claim about actual IgG glycan structures.** Enzyme transcript is not glycan. This remains
  true no matter how well the enzymes are measured, and it is the limitation most likely to be
  elided once the numbers look clean.
- **Any HPV comparison.** All HNSCC samples here are HPV+; there is no HPV− arm.
- Treating the single influenza PBMC ASC or single naive B-cell sample as a comparison group.
  n = 1 each; they are context, not controls.

## 4. The two-sided framework, and what it is not

Stage 3 measured FcγR expression on tumour myeloid cells. Stage 7 measures glycosylation machinery
in tumour-infiltrating ASCs. Together they describe both ends of an antibody effector axis in
HPV+ HNSCC: the cells that make antibody, and the cells that read it.

**This is a conceptual framework, not a measured interaction.** Different patients, different
cohorts, different assays. No ligand-receptor inference, no co-expression analysis across cohorts,
no claim that the glycans produced by these ASCs engage the receptors on those myeloid cells.
Stating the two halves side by side is the contribution; connecting them causally is not available
and must not be implied.

## 5. Execution

`scripts/asc_glyco.py` — reads the 15 `*.counts.txt.gz` files, maps Ensembl IDs to the panel,
writes per-sample counts/CPM/log2CPM plus the identity-control check. **Computes no test.**

Data: GSE149327 (Wieland et al., *Nature* 2021, PMID 33208941), ~75 MB.
