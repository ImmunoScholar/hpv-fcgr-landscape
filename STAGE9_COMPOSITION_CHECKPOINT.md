# Stage 9 checkpoint — is the `FCGR2B` increase a composition artefact?

**Verdict: `NOT EXPLAINED BY COMPOSITION`, with one caveat about how the strata behaved.**

**Within a single marker-matched stratum, `FCGR2B` is still 6.46-fold higher in tumour than blood,
in 21 of 21 patients** (p = 9.54 × 10⁻⁷, dz = +2.58, mean diff +2.691 log2, substantive by the
D-14 floor). Median cells per patient: 534 blood, 237 tumour.

## 1. What this settles

The threat was that Stage 3's `MONO_MAC` class pools blood monocytes with tumour macrophages, so
the 9.18-fold increase might restate the fact that tumours contain macrophages. **It does not.**
Holding marker profile constant, the increase persists at 6.46-fold with the same 21/21 unanimity.

**The drop from 9.18 to 6.46 is informative.** Roughly a third of the original fold change is
attributable to compositional differences between compartments; the remaining two thirds are not.
The honest statement is that composition contributes but does not explain the finding.

## 2. The caveat: the stratification did not separate two populations

**No patient had ≥ 30 macrophage-like cells in both compartments — the stratum is empty.** Nearly
every myeloid cell in both compartments scored monocyte-like.

**This is most likely a scaling artefact of the scoring rule, not biology.** `S100A8` and `S100A9`
are among the most abundant transcripts in myeloid cells, so a mean-CP10K score across
`FCN1`/`S100A8`/`S100A9`/`SELL`/`VCAN` will almost always exceed one across
`C1QA`/`C1QB`/`APOE`/`TREM2`/`MRC1`. The rule compares raw magnitudes rather than relative
enrichment, so it is biased toward the monocyte set by construction.

**Consequence:** the planned two-stratum comparison was not performed. What ran is a comparison
within the dominant stratum. That still answers the compositional question — the cells being
compared are transcriptionally matched on ten markers — but it does **not** establish anything
about macrophage-like cells, which this analysis cannot see.

A corrected version would z-score each marker set across cells before comparing, or assign strata
by relative rank rather than absolute mean. **That threshold is not changed retrospectively here.**

## 3. Limits

1. The macrophage-like stratum is **not evaluable**, so no statement covers those cells (§2).
2. **No monocyte-versus-macrophage identity claim is made**, per §2 of the pre-registration and
   `CHANGELOG.md` D-1. "Monocyte-like" means "scored higher on that marker set".
3. Transcript abundance only. Protein and receptor function are not established.
4. One cohort, unreplicated, CD45-sorted, cross-sectional.
5. `FCGR2B` detection remains low in blood, so part of the difference reflects a move from
   near-undetectable to detectable. Detection rates must accompany the fold change.

## 4. Effect on the headline

The Stage 3 finding survives its most serious challenge. Reported hereafter as: **`FCGR2B`
transcript abundance is substantially higher in tumour myeloid cells than in paired blood,
9.18-fold overall and 6.46-fold within marker-matched cells, in 21 of 21 patients** — with the
composition contribution stated, and still one cohort, transcript-level, unreplicated.
