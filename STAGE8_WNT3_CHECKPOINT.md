# Stage 8 checkpoint — WNT3–B4GALT1 cross-dataset check

**Verdict: `UNINFORMATIVE`, not negative. The positive control failed, so the design cannot
resolve co-expression at n = 12.**

GSE270270, 12 B-cell samples. Spearman, permutation p. Predictions fixed before running.

| Test | Genes | rho | p |
|---|---|---|---|
| **H1** | `WNT3` vs `B4GALT1` | **−0.280** | 0.376 |
| **H2 control** | `B4GALT1` vs `ST6GAL1` | **−0.063** | 0.850 |
| H3 control | `WNT3` vs `MZB1` | −0.238 | 0.457 |
| extra | `WNT3` vs `FUT8` | −0.392 | 0.212 |
| extra | `WNT3` vs `MGAT1` | +0.168 | 0.602 |

**H2 is the result that matters.** `B4GALT1` and `ST6GAL1` are both established IgG-glycan enzymes
acting in sequence on the same substrate, and they show **rho = −0.063**. If the design cannot
recover a correlation between those two, it cannot be trusted to detect or exclude one between
`WNT3` and `B4GALT1`. **H1's null is therefore uninterpretable, not evidence of absence.**

Why: 12 samples, and the expression ranges are narrow (`B4GALT1` 205–459 CPM, `ST6GAL1` 395–601).
Co-expression needs either more samples or a wider dynamic range than this cohort provides.

**`WNT3` is also barely expressed** — median 5.31 CPM, minimum 0.99, against `B4GALT1` at 271 and
`ST6GAL1` at 482. At that level a rank correlation is driven largely by measurement noise.

## What this settles

**Nothing about WNT3, and that is the honest answer.** The gene remains what
`GLYCAN_EVIDENCE_MATRIX.md` §2.1 called it: a single-study association lead with no
glycosyltransferase activity, now with a failed cross-dataset check that was underpowered by
construction.

**The transcript–glycan arm was never tested.** IgG galactosylation values are not in GEO. Testing
the actual relationship needs the supplementary data of PMID 42667654.

## Recorded defect

The group tally printed `Lean 4, Obese_T2D 8`, collapsing the obese-non-T2D samples into the T2D
group, because `"T2D" in filename` also matches `Obese_non_T2D`. The group labels are **not used in
any correlation**, so no result changes — but the printed tally is wrong and the substring test
should have been anchored.

## Recommendation

Drop `WNT3`. Prioritise `B4GALT1` and `ST6GAL1`, where enzymology is established, our ASC
measurements exist, and GSE270270 quantifies the matching glycan traits — making them the only
genes where the two datasets could ever be compared.
