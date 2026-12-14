# Transcript–glycan evidence matrix

**Purpose: stop arbitrary gene selection.** A gene enters an analysis only if its biochemical link
to a named Fc glycan feature is established *and* it is measurable in the samples at hand.

**Built 2026-12-14.** Columns E and F are **measured** from this project's own data (Stage 6
detection rates in myeloid scRNA-seq; Stage 7 median CPM in sorted ASCs). Columns A–C state
established enzymology. **Column D is deliberately left as a verification task, not filled from
memory** — see §3.

## 1. The matrix

| Gene | A. Biochemical function | B. Fc glycan feature affected | C. Link established | D. Human study measuring both expression and IgG glycans | E. ASC median CPM (Stage 7) | F. Evaluable |
|---|---|---|---|---|---|---|
| `FUT8` | α1,6-fucosyltransferase; adds **core fucose** to the innermost GlcNAc | **Core fucosylation** | **Yes, definitive.** Afucosylated IgG has markedly enhanced FcγRIIIa binding and ADCC; this is the basis of glyco-engineered therapeutic antibodies | needs verification | 57 | **Yes, bulk only** (scRNA-seq detection 0.028) |
| `B4GALT1` | β1,4-galactosyltransferase; adds **galactose** to antennary GlcNAc | **Galactosylation** (G0/G1/G2) | **Yes.** Rate-limiting for IgG galactosylation; galactosylation modulates C1q binding and CDC | needs verification | 41 | **Yes, bulk and single-cell** (0.211/0.312) |
| `ST6GAL1` | α2,6-sialyltransferase; caps galactose with **sialic acid** | **Sialylation** | **Yes.** Sole enzyme for α2,6-sialylation of IgG Fc; sialylation is linked to reduced FcγR affinity | needs verification | 519 | **Yes, bulk only** (0.053) |
| `MGAT3` | GlcNAc-transferase III; adds the **bisecting GlcNAc** | **Bisection**; also blocks further branching | **Yes.** Bisecting GlcNAc sterically prevents core fucosylation, indirectly raising ADCC | needs verification | 4.8 | **Bulk only, and low** (0.000 in scRNA-seq; 4.8 CPM) |
| `MGAT1` | GlcNAc-transferase I; **initiates** complex-type processing | Gatekeeper for all complex Fc glycans | **Yes.** Loss blocks complex N-glycan synthesis entirely | needs verification | **257** | **Yes, bulk and single-cell** (0.350/0.553) |
| `MGAT2` | GlcNAc-transferase II; builds the **second antenna** | Biantennary structure | **Yes** | 1.9 | **Marginal** (0.071/0.220 single-cell; 1.9 CPM) |
| `MAN2A1` | α-mannosidase II; **trims mannose** before branching | Complex vs high-mannose | **Yes.** High-mannose IgG is cleared faster and binds FcγR differently | needs verification | 34 | **Yes, bulk and single-cell** (0.108/0.138) |
| `MAN2A2` | α-mannosidase II isoform | Complex vs high-mannose | Partly redundant with `MAN2A1` | 26 | **Bulk only** (0.054/0.062) |
| `MGAT4A` | GlcNAc-transferase IVa; **tri-antennary** branching | Branching | Yes, but **Fc glycans are predominantly biantennary**, so relevance to IgG Fc is limited | 11 | Bulk only |
| `MGAT5` | GlcNAc-transferase V; **tetra-antennary** branching | Branching | Yes, but **largely irrelevant to Fc** for the same reason | 2.8 | Bulk only |
| `B4GALT2` | β1,4-galactosyltransferase 2 | Galactosylation | Minor contributor relative to `B4GALT1` | 19 | Bulk only |
| `SLC35C1` | **GDP-fucose** transporter into the Golgi | Substrate supply for `FUT8` | **Yes.** Loss causes leukocyte adhesion deficiency II via global hypofucosylation | needs verification | 26 | **Yes** |
| `SLC35A2` | **UDP-galactose** transporter into the Golgi | Substrate supply for `B4GALT1` | **Yes** | 34 | **Yes** |
| `IKZF1` | Transcription factor (Ikaros) | None directly; nominated by IgG-glycan GWAS/network studies | **Regulatory, not enzymatic.** Cannot be assigned a glycan feature | measured in Stage 7 | Expression only; **no mechanistic claim available** |
| `RUNX1` | Transcription factor | As above | As above | measured | As above |
| `RUNX3` | Transcription factor | As above | As above | measured | As above |

## 2. What the matrix immediately rules out

- **`MGAT4A` and `MGAT5` should not be interpreted as Fc glycan determinants.** They build tri- and
  tetra-antennary structures; IgG Fc glycans are overwhelmingly biantennary. Their prominent
  variation across B-cell states in Stage 7 (2.8 vs 58 CPM) is real but **says little about Fc**.
  This is exactly the arbitrary selection the matrix exists to prevent — and it catches a gene this
  project already reported.
- **`MGAT3` is too low to interpret** (4.8 CPM in ASCs, 0.000 detection in myeloid cells) despite
  being mechanistically important.
- **`IKZF1`, `RUNX1`, `RUNX3` cannot carry a glycan claim at all.** They were nominated by
  association studies; no enzymatic step attaches to them. Expression differences in them are
  hypothesis-generating only.
- **`MGAT2` is marginal in both assays** and should be reported as such, not as absent.

## 3. Column D is unfilled on purpose

Whether a human study has measured both the expression of a given gene *and* actual IgG
glycosylation in the same subjects is a factual claim about the literature. Filling it from memory
would put unverifiable citations into a document whose purpose is to stop unsupported claims.

**The one lead identified: GSE270270** ("B Cell Mechanisms Underlie IgG Glycan Alterations in
Obesity", PMID 42667654). B-cell RNA-seq from **12 subjects**, 4 lean / 4 obese / 4 obese with
T2D, and the study measures IgG Fc galactosylation and sialylation in those same subjects. That is
a genuine transcript-plus-glycan pairing in humans.

**Two limits before it is treated as a bridge.** The individual-level glycan values are **not in
GEO** — GEO carries the expression matrices only, so the glycan data must come from the paper's
supplementary files. And the cohort is **obesity, not cancer**, so it can support the general
transcript→glycan link but says nothing about HNSCC.

A second study was referred to as "the Wiggins study" without an identifier. **It has not been
located or verified** and is not relied on here.

## 4. How this changes the project

Stage 7 reported enzyme expression across B-cell states. The matrix says which of those readings
can bear weight: **`FUT8`, `B4GALT1`, `ST6GAL1`, `MGAT1`, `MAN2A1` and the two transporters**, with
`MGAT4A`/`MGAT5` demoted and the transcription factors restricted to hypothesis generation.

It does not close the gap that matters. **Transcript is not glycan**, and no amount of enzymology
in column A changes that. Closing it requires either the GSE270270 supplement, which tests the
link in a different disease, or mass spectrometry on IgG from these patients, which does not exist.
