# Stage 8 checkpoint — WNT3–B4GALT1 cross-dataset check

**Verdict: `INCONCLUSIVE`. EXPLORATORY — no separate dated pre-registration exists for this
stage, so the predictions in the script header carry no pre-registration status and are treated
as exploratory specifications.**

GSE270270, 12 B-cell samples. Spearman, permutation p. Predictions fixed before running.

| Test | Genes | rho | p |
|---|---|---|---|
| **H1** | `WNT3` vs `B4GALT1` | **−0.280** | 0.376 |
| **H2 control** | `B4GALT1` vs `ST6GAL1` | **−0.063** | 0.850 |
| H3 control | `WNT3` vs `MZB1` | −0.238 | 0.457 |
| extra | `WNT3` vs `FUT8` | −0.392 | 0.212 |
| extra | `WNT3` vs `MGAT1` | +0.168 | 0.602 |

**H2 was mislabelled as a positive control and is withdrawn as one.** Two enzymes acting in
sequence on the same substrate need not have correlated transcript abundance; sequential enzymology
does not predict co-expression. Its rho = −0.063 is therefore not evidence that the design is
broken, and it was wrong to frame it that way.

**H3 was also mislabelled.** `MZB1` is not an unrelated gene: it has an established role in
antibody secretion and ER protein folding in B cells, so it is a poor negative control here.

**What remains true: H1 is inconclusive, and must not be read as biological absence.**
rho = −0.280 at n = 12 is a pooled transcript correlation with wide uncertainty. It neither
supports nor excludes a `WNT3`–`B4GALT1` relationship.

**A pooled correlation is the wrong statistic here.** The 12 samples are 4 lean, 4 obese without
T2D and 4 obese with T2D. A pooled rho can reflect differences *between* groups rather than a
relationship between genes *within* individuals, and this analysis did not separate the two. A
corrected version needs per-group values, individual data points shown, and a group-adjusted
estimate carrying an explicit small-sample warning.

**Normalisation was CPM on raw counts.** A documented count-based workflow (edgeR TMM with logCPM,
or DESeq2 with VST) would be the appropriate choice, retaining integer counts and sample metadata.

**`WNT3` is also barely expressed** — median 5.31 CPM, minimum 0.99, against `B4GALT1` at 271 and
`ST6GAL1` at 482. At that level a rank correlation is driven largely by measurement noise.

## What this settles

**Nothing about WNT3 either way.** Critically, **this analysis tested the wrong hypothesis.**
The published work shows `WNT3` overexpression *reduces* IgG galactosylation and sialylation in two
experimental systems, but **the effect was not consistently explained by `B4GALT1` expression** —
`B4GALT1` fell only modestly in HEK293FS cells and did not change in ARH-77 B lymphoblasts, leading
those authors toward non-canonical mechanisms.

So the hypothesis to test is **not** "`WNT3` acts through `B4GALT1` transcript abundance". It is
that **`WNT3` may influence Fc galactosylation and downstream sialylation through mechanisms not
mediated by `B4GALT1` transcript levels**. A co-expression test cannot address that.

`WNT3` is therefore withdrawn **only from the `B4GALT1` co-expression marker role**, not from the
biological hypothesis, where it remains a live candidate.

**The transcript–glycan arm was never tested, and the data are not in the supplement.** The
published data-availability statement directs glycan-data requests to the **corresponding author**;
GEO holds RNA-seq only. The study measured **11 derived IgG glycan traits** (galactosylation,
sialylation, core fucosylation, high-mannose) with B-cell RNA-seq on 4 participants per group.
Obtaining individual-level glycan values, de-identified sample IDs and clinical group is the
decisive next step. Its qPCR analyses covered more participants than the RNA-seq, and whether those
can be matched to glycan values must be asked, not assumed.

## Recorded defect

The group tally printed `Lean 4, Obese_T2D 8`, collapsing the obese-non-T2D samples into the T2D
group, because `"T2D" in filename` also matches `Obese_non_T2D`. The group labels are **not used in
any correlation**, so no result changes — but the printed tally is wrong and the substring test
should have been anchored.

## Recommendation

Do not drop `WNT3` from the biological hypothesis; drop the co-expression framing. The next step
is the matched glycan data, not another transcript-transcript test.

**GSE270270 is an obesity cohort.** It can supply mechanistic context and a methodological bridge.
**It cannot validate an HPV-specific mechanism.**
