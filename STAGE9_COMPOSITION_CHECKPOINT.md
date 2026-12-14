# Stage 9 checkpoint — is the `FCGR2B` increase a composition artefact?

**Verdict: `RESTRICTED TO THE MONOCYTE-LIKE STRATUM`. The compositional explanation is made less
likely, not excluded.**

**Within a single marker-matched stratum, `FCGR2B` is still 6.46-fold higher in tumour than blood,
in 21 of 21 patients** (p = 9.54 × 10⁻⁷, dz = +2.58, mean diff +2.691 log2, substantive by the
D-14 floor). Median cells per patient: 534 blood, 237 tumour.

## 1. What this settles

The threat was that Stage 3's `MONO_MAC` class pools blood monocytes with tumour macrophages, so
the 9.18-fold increase might restate the fact that tumours contain macrophages. **Within the
monocyte-like stratum it is not explained that way:** holding marker profile constant, the increase
persists at 6.46-fold with the same 21/21 unanimity.

**But the pre-registration specified two strata and only one was evaluable**, so the compositional
explanation is **not ruled out** — nothing here covers macrophage-like cells.

**The earlier claim that composition accounts for about a third of the effect is withdrawn.** On
the log2 scale the paired difference falls from 3.199 to 2.691, a reduction of **0.51 log2, or 16%**
of the original — not a third. More importantly, **the two numbers are not a decomposition.** They
are computed on different cell subsets under the same normalisation, so their difference cannot be
assigned to composition at all. **No quantified compositional fraction is claimed.**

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

A corrected version z-scores each marker set across cells before comparing. **The original is not
changed retrospectively** — it stands as the first analysis, with the corrected version reported
separately in `scripts/strata_z_test.py` output (Stage 9b).

## 3. Limits

1. The macrophage-like stratum is **not evaluable**, so no statement covers those cells (§2).
2. **No monocyte-versus-macrophage identity claim is made**, per §2 of the pre-registration and
   `CHANGELOG.md` D-1. "Monocyte-like" means "scored higher on that marker set".
3. Transcript abundance only. Protein and receptor function are not established.
4. One cohort, unreplicated, CD45-sorted, cross-sectional.
5. `FCGR2B` detection remains low in blood, so part of the difference reflects a move from
   near-undetectable to detectable. Detection rates must accompany the fold change.

## 4. Effect on the headline

Reported hereafter as: **`FCGR2B` transcript abundance is substantially higher in tumour myeloid
cells than in paired blood — 9.18-fold overall, and 6.46-fold within the monocyte-like stratum, in
21 of 21 patients.** The compositional explanation is made less likely but is not excluded, since
the macrophage-like stratum was unevaluable. One cohort, transcript-level, unreplicated.

**Also to be stated:** `FCGR2B` expression in HNSCC tumour myeloid cells is already described in
the literature. What is added here is a paired within-patient quantification, not a new mechanism.

---

# Stage 9b — corrected classification (added 2026-12-14)

**Verdict: `NOT EXPLAINED BY COMPOSITION`. The pre-registered two-stratum condition is met.**

Marker scores z-scored across cells before assignment, so strata reflect **relative enrichment**
rather than absolute transcript abundance. Stage 9 above is unchanged and stands as the first
analysis.

| Stratum | patients | mean diff (log2) | fold | dz | p | up | verdict |
|---|---|---|---|---|---|---|---|
| monocyte-like | **21** | +3.561 | **11.80×** | +3.07 | 9.54 × 10⁻⁷ | **21/21** | substantive |
| macrophage-like | **21** | +2.842 | **7.17×** | +3.11 | 9.54 × 10⁻⁷ | **21/21** | substantive |

Median cells per patient: 338/181 (mono-like, blood/tumour) and 188/178 (mac-like). No unassigned
cells.

**`FCGR2B` is higher in tumour in both strata, in every patient, at substantive magnitude.** Per §4
of the pre-registration this is the outcome under which the compositional explanation fails: the
increase cannot be produced by a shift in the proportions of these two marker-defined populations,
because it is present within each of them separately.

The z-scoring fixed exactly the bias the Stage 9 checkpoint predicted — the raw-mean rule assigned
essentially every cell to the monocyte-like set because `S100A8`/`S100A9` dominate it.

**What this still does not do.** Z-scoring assigns cells by **relative** marker enrichment, which
partitions the compartment but does not demonstrate that two discrete populations exist. The claim
is therefore about **composition as an explanation**, not about cell identity — `CHANGELOG.md` D-1
stands, and "macrophage-like" means "scored higher on that marker set".

**No compositional fraction is claimed.** The stratified fold changes (11.80 and 7.17) are computed
on different cell subsets from the unstratified 9.18 and are not a decomposition of it.

**Unchanged:** transcript abundance only; one cohort; unreplicated; CD45-sorted; cross-sectional;
`FCGR2B` blood detection is low, so detection rates must accompany any fold change. And `FCGR2B`
expression in HNSCC tumour myeloid cells is already in the literature — the contribution here is
the paired within-patient quantification.

---

# Stage 9c — common-reference cell states (added 2026-12-14)

**Verdict: `NOT EXPLAINED BY COARSE COMPOSITION`. This is the strictest version of the control
available in this dataset, not proof that composition is eliminated.**

Stage 9b z-scored marker scores **within each sample**, so "macrophage-like" in blood was not
defined on the same scale as in tumour — the strata were not comparable across the compartments
being compared. Stage 9c pools **every myeloid cell from all 52 samples**, computes one mean and sd
per score across that pool (`mac` 0.3395 ± 0.7501, `mono` 2.1876 ± 1.2552), and assigns states
against those common statistics. Cell states are therefore **jointly defined and directly
comparable between compartments.**

| Shared state | patients | mean diff (log2) | fold | dz | p | up |
|---|---|---|---|---|---|---|
| monocyte-like | 20 | +2.110 | **4.32×** | +1.27 | 2.0 × 10⁻⁴ | 19/20 |
| macrophage-like | 20 | +2.881 | **7.36×** | +2.97 | 1.9 × 10⁻⁶ | **20/20** |

Both substantive by the D-14 floor. One patient fewer than Stage 9b, which reassigns cells.

**The compositional shift is real, and it is not the explanation.** The state proportions do move
between compartments — monocyte-like median 383 cells in blood against 98 in tumour, macrophage-like
130 against 238 — confirming tumour myeloid cells are more macrophage-like. **`FCGR2B` nonetheless
rises within each state separately.** A proportion shift cannot produce an increase that is present
inside both groups.

**The effect is stronger in macrophage-like cells** (7.36× and 20/20, against 4.32× and 19/20), so
the two are not equivalent. The increase is present in both and larger in one.

## Deviation from the pre-registration, recorded

**§3 of `STAGE9_COMPOSITION_PREREG.md` requires cells scoring zero on both marker sets to be
reported as unassigned. Stage 9c does not implement that rule.** The script assigns every cell by
`ifelse(zm > zo, "mac_like", "mono_like")` and then hard-sets `n_unassigned <- 0L`.

Why it changed: against a **common reference**, a score of zero is no longer a neutral value — it is
a position relative to the pooled mean, so "zero on both sets" stops being meaningful. Standardised
scores are comparable, so every cell gets a side.

**The consequence is that cells expressing neither marker set are forced into a stratum**, where
Stage 9 and 9b would have set them aside. The reported `unassigned` count of 0 is therefore a
property of the code, not an observation. A reviewer comparing the pre-registration with the script
would be right to flag this, which is why it is stated here rather than reconciled quietly.

**Sensitivity analysis not performed:** the common reference pools all cells, so samples with more
cells weight it more heavily. A patient-balanced reference (equal weight per patient, or per
patient-compartment) would test whether the state boundary moves. **This has not been run**, and the
Stage 9c result should be read with that open.

## Three limits that survive Stage 9c

1. **These are marker-defined partitions, not validated cell identities.** Each cell goes to
   whichever standardised score is higher. That produces two comparable analytical groups; it does
   not establish two discrete biological populations (`CHANGELOG.md` D-1).
2. **Finer cell-state differences are not excluded.** Within either group, tumour and blood cells may
   still differ in activation, differentiation or inflammatory state, any of which could affect
   `FCGR2B`. A two-way marker partition cannot rule that out. **This is the strongest remaining
   alternative explanation**, and it would require joint clustering or reference mapping to address.
3. **The result is unreplicated.** GSE309368 did not meet the pre-registered cell-recovery gate
   (4 pairs against a floor of 6), so the replication test **was not possible** — which is not the
   same as having failed. This remains a single-cohort finding.

**What remains unchanged:** No compositional fraction is claimed — the
three fold changes (9.18 unstratified, 4.32, 7.36) come from different cell subsets and are not a
decomposition. Transcript abundance only; one cohort; unreplicated; CD45-sorted; cross-sectional;
`FCGR2B` blood detection is low, so detection rates accompany any fold change. `FCGR2B` in HNSCC
tumour myeloid cells is already described in the literature; the contribution is the paired
within-patient quantification under jointly defined cell states.
