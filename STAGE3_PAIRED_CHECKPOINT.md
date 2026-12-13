# Stage 3 checkpoint — paired compartment analysis

**Verdict: `COMPLETE — POSITIVE RESULT`. The first positive finding in this project.**

**The Fcγ receptor balance shifts toward inhibition between blood and tumour. The inhibitory
receptor `FCGR2B` rises 9.18-fold in every one of 21 patients, while the two activating receptors
move by less than two-fold and in opposite directions.**

Run 2026-12-12 against `STAGE3_PAIRED_PREREG.md`, frozen the same day before any paired value
existed. No threshold was moved. One prediction was falsified (P1) and the blind one held (P2).

---

## 1. Result

MONO_MAC, **21 complete pairs** (17 HPV−, 4 HPV+) — exactly the pre-registered count. Excluded:
HNSCC_3 (421/94 cells), 19 (577/28), 20 (216/31), 21 (221/27), 22 (487/62). Paired difference is
**tumour − blood**; positive means higher in tumour.

| Gene | mean diff (log2) | fold | dz | p | p (BH) | patients up | §4.1 verdict |
|---|---|---|---|---|---|---|---|
| **`FCGR2B`** (inhibitory) | **+3.199** | **9.18× up** | +3.48 | **9.54 × 10⁻⁷** | *secondary* | **21/21** | substantive |
| `FCGR2A` (activating) | +0.851 | 1.80× up | +1.14 | 4.77 × 10⁻⁶ | **1.43 × 10⁻⁵** | 20/21 | consistent but small |
| `FCGR3A` (activating) | −0.715 | **1.64× down** | −0.68 | 0.0101 | **0.0152** | 5/21 | consistent but small |
| `FCGR1A` (activating) | +0.358 | 1.28× up | +0.41 | 0.1373 | 0.1373 | 12/21 | **trivial** |

`FCGR2B`'s p is the **floor p-value** for n = 21 — every patient moved the same way, so the test
cannot return anything smaller. `FCGR1A` is non-significant *and* trivial by magnitude; 12/21
patients up is near-even, consistent with no effect.

**The shape of the result is what matters.** The single inhibitory receptor rises nine-fold and
unanimously. The activating receptors change by under two-fold, and not even in agreement with
each other — `FCGR2A` up, `FCGR3A` down. On the activating:inhibitory axis the tumour myeloid
compartment is configured far more inhibitorily than the same patient's circulating compartment.

### Mandatory detection caveat (`STAGE3_PAIRED_PREREG.md` §4.1, §7)

`FCGR2B` detection is **0.041 in blood and 0.316 in tumour** — a 7.7-fold widening. Because blood
detection sits near the floor, blood `log2(CPM+1)` is itself near-floor (3.513 against tumour's
6.713), so **part of the +3.199 difference is a move from near-undetectable to detectable rather
than a graded change in level.** The direction and the unanimity are not in doubt; the magnitude
must always be quoted with both detection rates. This is the caveat the pre-registration demanded,
and it is not a reason to discount the finding — `FCGR2B` being unmeasurable in blood *is* part of
the observation.

### The balance framing is now viable

Tumour `FCGR2B` detection **0.316 ≥ 0.10**, the pre-registered floor. **For the first time in this
project the activating:inhibitory balance is measurable**, in the compartment where it matters.
Per §7 a ratio may now be computed **as a secondary outcome only**, quoting both detection rates.
Stage 2 could not do this: blood detection of 0.041 left the inhibitory arm resting on ~20 of 500
cells per patient.

## 2. Predictions

**P2 — BLIND — CONFIRMED, decisively.** `FCGR2B` higher in tumour: +3.199 log2, 21/21 patients.
This was predicted from Hussain et al. 2022 (*J Exp Clin Cancer Res*), which reports TAMs as
"FcγRIIb-bright relative to healthy tissue counterparts" with HIF and AP-1 driving `FCGR2B`
transcription under hypoxia. **I had not looked at tumour `FCGR2B` in any cohort when the
prediction was frozen.** The TAM FcγRIIb-bright phenotype reproduces in HNSCC.

**P4 — HOLDS, via `FCGR2B`** (|dz| = 3.48 and |mean diff| = 3.199 both clear the amended
conjunction). `FCGR3A` does **not** meet it (|dz| = 0.68, |mean diff| = 0.715) — worth noting that
the D-14 amendment, made before the run and designed to be harder, correctly excluded the weaker
gene.

**P1 — FALSIFIED.** I predicted `FCGR3A` *higher* in tumour (Bruggeman et al. 2019: tissue
macrophages FcγRIII-high, blood monocyte-derived FcγRIII-low). Observed: **1.64-fold LOWER** in
tumour, in 16 of 21 patients, significant at p(BH) = 0.0152. P1 was declared **confirmatory, not
blind**, because the direction appeared in Stage 1 detection rates — so this is a falsified
prediction that I had also, wrongly, believed was the safe one.

### Why P1 failed — the same error a third time

**I predicted from detection rates and tested expression. They move in opposite directions here.**

| Gene | detection blood → tumour | expression blood → tumour |
|---|---|---|
| `FCGR1A` | 0.215 → 0.319 (up) | 5.926 → 6.284 (up) |
| `FCGR2A` | 0.364 → 0.587 (up) | 6.917 → 7.768 (up) |
| `FCGR2B` | 0.041 → 0.316 (up) | 3.513 → 6.713 (up) |
| **`FCGR3A`** | **0.241 → 0.385 (UP)** | **8.195 → 7.480 (DOWN)** |

**`FCGR3A` is detected in more tumour myeloid cells while contributing a smaller share of the
transcriptome.** More cells express it, each at a lower level.

**I checked the obvious technical explanation and it does not hold.** Median genes per cell is
1,080 in blood and 1,152 in tumour — a ratio of **1.07**, far too small to produce a 1.64-fold
drop. The dissociation is not a library-complexity artefact.

The interpretable reading: blood contains a CD16-high non-classical monocyte subset expressing
`FCGR3A` very highly per cell, and the pseudobulk mean is dominated by it; the tumour compartment
expresses `FCGR3A` more *broadly* but less *intensely*.

> **CORRECTED 2026-12-12 by `STAGE4_PERCELL_CHECKPOINT.md` (see `CHANGELOG.md` D-18).** The word
> "dominated" is too strong. Stage 4 confirmed that the high-`FCGR3A` blood cells **do** carry a
> non-classical monocyte signature (`MS4A7`, `LST1`, `CDKN1C`, `TCF7L2` up; `S100A8/9` down; all
> p(BH) = 2.23 × 10⁻⁶) — but found **no concentration difference** between compartments among
> expressing cells (Gini 0.481 v 0.461, p = 0.3884). `FCGR3A` expression is a **continuum, not two
> populations**, so blood's higher mean draws on a graded upper tail enriched for non-classical
> monocytes rather than on a separable subset. The Stage 3 result itself is unaffected. **Pseudobulk cannot distinguish "few cells
expressing highly" from "many cells expressing weakly"** — that is a real limit of the chosen
statistic, and separating the two needs per-cell analysis, which this pre-registration excludes.

This is the **third** instance in this project of predicting from one statistic and testing
another (`CHANGELOG.md` D-6; Stage 1 prediction #1). The lesson is recorded again, more narrowly:
detection breadth and expression level are not interchangeable, and a prediction must name the
statistic it will be judged on.

## 3. HPV — descriptive only, never tested

Only **4 HPV+ patients** have complete pairs, so the HPV × compartment interaction has ~0.00
power. The script computes **no p-value** for any HPV comparison, by design.

| Gene | HPV− median (n=17) | HPV+ median (n=4) |
|---|---|---|
| `FCGR1A` | +0.203 | +0.280 |
| `FCGR2A` | +0.732 | +0.422 |
| `FCGR3A` | −0.855 | −0.922 |
| `FCGR2B` | +3.011 | +3.514 |

The arms look similar and the compartment shift appears in both. **That observation is
untestable here and must not be presented as evidence of HPV-independence** — 4 patients cannot
support it.

## 4. What this does and does not establish

**Established:** within the same patient, the tumour myeloid compartment carries markedly more
`FCGR2B` than the circulating compartment, with modest and discordant changes in activating
receptors. The within-patient design makes each patient their own control, so **anatomical
subsite — the confound that ended Stage 1 — cannot explain it.** That is the one confound this
design genuinely removes.

**Not established, and carried with every statement of the result:**

1. **CD45-sorted cohort.** This is the CD45+ myeloid compartment, and sort efficiency may itself
   differ between tumour and blood.
2. **Compartment is not ontogeny.** `CHANGELOG.md` D-1 stands: no monocyte-versus-macrophage
   claim. A tumour myeloid cell may be recruited or resident, and this cannot tell which.
3. **Not causal, and not a trajectory.** Two compartments sampled once, not the same cells
   followed over time.
4. **One cohort, one site, no replication.** GSE182227 and GSE226620 have no blood, and
   GSE226620 failed its gate anyway.
5. **No function measured.** `FCGR2B` transcript is not FcγRIIb protein and not phagocytic
   capacity. The functional claim in Hussain 2022 rests on assays this project has not done.
6. Smoking, age and stage are absent from the GEO records.
7. **Pseudobulk hides within-compartment composition** (§2), which is exactly what the `FCGR3A`
   result turns on.

## 5. Why this result exists at all

Stage 2 tested the same genes in the same patients and found nothing: bounded null at d = 1.30
against effects of |d| ≤ 0.37. The difference is entirely the **statistic**, not the data —
Stage 2 compared patients to each other and discarded the pairing; Stage 3 compared each patient
to themselves.

`FCGR2B` moved by 9.18-fold within patients. It was invisible between them.

## 6. Provenance

`results/stage3/PROVENANCE.sha256`, written at run time:

| sha256 (first 16) | File |
|---|---|
| `b67f19afcced4084` | `results/stage3/paired_pseudobulk.tsv` (2,704 rows = 26 × 2 × 4 × 13) |
| `f2fe53d8d1f04039` | `scripts/paired_pseudobulk.R` |
| `68f5b540217a99b5` | `scripts/paired_test.py` |

Verify with `sha256sum -c PROVENANCE.sha256` from the project root. The extractor was derived from
the audited `blood_pseudobulk.R` by a scripted edit of 38 added and 19 removed lines, confined to
the three changes §3 permits, so the classification rules are provably those that produced the
Stage 1 counts.

## 7. What must not happen next

- No threshold in `STAGE3_PAIRED_PREREG.md` may move now this output exists.
- **No HPV claim from §3.** Not even "the shift is HPV-independent".
- No per-cell or subset analysis of `FCGR3A` under this pre-registration, however tempting §2 makes
  it. It is a new hypothesis and needs its own.
- NK (5 complete pairs) and B (4) may not be tested; ASC has 0.
- `FCGR2B` magnitude may never be quoted without its two detection rates.
- No functional or therapeutic claim. See limitation 5.
