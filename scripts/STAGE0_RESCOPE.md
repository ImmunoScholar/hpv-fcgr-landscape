# Stage 0 re-scope — from a between-patient HPV contrast to a within-patient compartment contrast

**Written 2026-12-11, after the Stage 2 blood null. Verdict: `RE-SCOPE`.**

The Stage 2 result is not evidence that FcγR biology is flat in HNSCC. It is evidence that the
**unpaired between-patient HPV contrast is the wrong statistic for the cohorts that exist.** The
smallest effect that design could detect was d = 1.30; the effects actually present are
|d| ≤ 0.37. Nothing about the data changed that — the design did.

---

## 1. The error I made, stated plainly

GSE139324 contains tumour **and** blood from the **same 26 patients**. I analysed the blood as an
independent 18 v 8 group comparison and discarded the pairing. That threw away the most powerful
feature of the dataset.

| Design | Test | Smallest detectable effect at 0.80 power |
|---|---|---|
| Blood only, HPV+ v HPV− (what ran) | Mann-Whitney, 18 v 8 | **d = 1.30** |
| Within patient, tumour v blood | Wilcoxon signed-rank, 21 pairs | **dz = 0.70** |
| Within patient, all patients | Wilcoxon signed-rank, 26 pairs | **dz = 0.60** |

**The paired design is roughly twice as sensitive, on data already downloaded, audited and
hashed.**

*Correction, 2026-12-12: this figure was first written as dz = 0.65 from a coarse power grid. A
finer run gives **dz = 0.70** at 21 pairs. The conclusion is unchanged — still roughly half of the
unpaired design's d = 1.30 — and 0.70 is the number the pre-registration freezes.* No new cohort, no cross-chemistry harmonisation, no ancestry mixing.

Paired power (Wilcoxon signed-rank, α = 0.05 two-sided, exact null to n = 20):

| n pairs | dz = 0.5 | dz = 0.8 | dz = 1.0 | dz = 1.5 |
|---|---|---|---|---|
| 26 (all patients) | 0.67 | 0.97 | 1.00 | 1.00 |
| 21 (complete myeloid pairs) | 0.57 | **0.93** | 0.99 | 1.00 |
| 17 (HPV− pairs) | 0.46 | 0.85 | 0.96 | 1.00 |
| 4 (HPV+ pairs) | 0.00 | 0.00 | 0.00 | 0.00 |

Pair counts come from the Stage 1 audit: myeloid ≥ 100 cells in blood for 18/18 and 8/8, in
tumour for 17/18 and 4/8. Complete pairs = 17 HPV− + 4 HPV+ = **21**.

## 2. The new primary question

**Within a patient, how does the Fcγ receptor activating:inhibitory balance differ between the
circulating myeloid compartment and the tumour-infiltrating myeloid compartment in HNSCC?**

Framed as **compartment**, not cell identity. `CHANGELOG.md` D-1 forbids monocyte-versus-
macrophage claims in this project, and single-cell expression cannot resolve ontogeny — a
tumour myeloid cell may be recruited or tissue-resident. The comparison is between
*compartments sampled from one patient*, which is what the data supports.

## 3. Directional predictions — and this time they are grounded

The blood arm's pre-registration had to **decline** a directional prediction (§6: "I have no
grounded directional prior and I am not inventing one"). That gap is now filled by literature,
which is the substantive argument for this re-scope rather than merely a statistical one.

**P1 — `FCGR3A` higher in tumour myeloid than in circulating myeloid.**
Tissue-resident macrophages from bone marrow, spleen, liver and lung express high FcγRIII, "in
direct contrast with the low expression on blood monocyte-derived macrophages"
([Bruggeman et al. 2019, PLoS ONE](https://consensus.app/papers/details/w:ba228c48-a6f6-4902-9899-abd640470d17/?utm_source=claude_code)).
**Declared limitation: this direction is already visible in data I have seen** — Stage 1
detection rates were 0.368 in tumour myeloid versus 0.249 in blood monocytes. P1 is therefore
**confirmatory of an observed direction, not a blind prediction**, and must be labelled as such.
The paired *test* has not been run and the statistic (expression, paired) differs from what was
observed (detection rate, unpaired), but the direction was not hidden from me.

**P2 — `FCGR2B` higher in tumour myeloid than in circulating myeloid. This one is blind.**
TAMs are "FcγRIIb-bright relative to healthy tissue counterparts", and hypoxia drives `FCGR2B`
transcription through HIF and AP-1
([Hussain et al. 2022, J Exp Clin Cancer Res](https://consensus.app/papers/details/w:d231c6ec-989a-4d61-9b75-62a463e1f2e0/?utm_source=claude_code)).
**I have not looked at tumour `FCGR2B` in either cohort.** P2 also resolves this project's
most persistent measurement problem: `FCGR2B` detection in blood monocytes is **0.041**, at the
floor, which is why no activating:inhibitory ratio was reportable at Stage 2. If P2 holds, the
inhibitory arm becomes measurable in the compartment where it matters, and the **balance**
framing — the original proposal's actual subject — becomes testable for the first time.

**P3 — `FCGR1A`: no direction predicted.** Bruggeman reports FcγRI expression "highly variable",
lowest in bone marrow and highest in alveolar macrophages. No prior for tumour.

**Magnitude prediction, in the form that worked.** At least one of `FCGR3A`/`FCGR2B` will show
**|dz| ≥ 0.8**. Compartment effects on myeloid phenotype are large relative to the
between-patient HPV effects that returned null. This is falsifiable, it is about the data, and it
is the opposite of the Stage 2 magnitude prediction — so it cannot be satisfied by the same
outcome.

**Why this is translationally real, not decorative.** FcγRIIb-bright macrophages have *reduced*
capacity to clear antibody-opsonised tumour cells, and blocking FcγRIIb partially restores
phagocytosis (Hussain 2022). A quantified blood→tumour shift toward the inhibitory receptor in
HNSCC therefore speaks to why antibody-dependent mechanisms underperform in this tumour type.

## 4. Novelty, measured not assumed

| Query | PubMed hits | Assessment |
|---|---|---|
| matched/paired/autologous blood + HNSCC + single-cell + myeloid | **0** | the specific design is unoccupied |
| `FCGR*` + head and neck + single-cell | 4 | none is a paired-compartment analysis |
| `FCGR*` + HPV + oropharyngeal | 2 | both ≥ 2018; the HPV × FcγR angle remains thin |
| **GSE139324 cited by** | **13** | **none FcγR-focused** |

Of the 13 reuse papers, two touch myeloid cells (M2 polarisation signatures, POSTN-fibroblast
→ M2 vesicles) and neither compares compartments within patients for FcγR.

**Two occupancy warnings, recorded because they constrain what may be claimed:**

1. **NK × HPV in GSE139324 is now taken** — "Distinct NK Cell Signatures Define Prognosis in
   HPV-Positive Versus HPV-Negative Head and Neck Cancer" (PMID 41827778, *Cancers* 2026). The
   Stage 2 NK exploratory arm must not be presented as novel.
2. **The general HPV immune-signature comparison in this cohort is taken** — PMID 36157879
   (*J Immunol Res* 2022). Only the FcγR-specific, compartment-paired question is open.

Additionally **PMID 41884853** (*Front Immunol* 2026) concerns CD64 (`FCGR1A`) on monocytes in
HNSCC. It must be read before `FCGR1A` is reported, as it may bear directly on P3.

## 5. What this re-scope gives up

**The HPV contrast is no longer primary, and the interaction is not answerable.** Only **4 HPV+
patients** have complete myeloid pairs; power at any plausible effect is ~0.00. HPV becomes a
**declared-underpowered descriptive stratifier** — reported, never tested.

That is a real loss. The original proposal was about HPV-associated reprogramming, and this
design cannot speak to it. The honest position: **the HPV question is not rescued, it is
replaced** by an adjacent question the data can answer. The Stage 1 and Stage 2 findings stand
as the answer to the original question — that it is not answerable at the available n, with the
required cohort quantified at ~250–285 patients.

**Other limitations carried forward:** GSE139324 is CD45-sorted, so this is the CD45+ myeloid
compartment and FcγR on non-immune cells is invisible; smoking, age and stage remain unavailable;
one cohort, one site, no replication for the paired design (GSE182227 has no blood).

## 6. Next steps, in order

1. **Pre-register the paired analysis** — predictions P1–P3 and the magnitude prediction above,
   frozen before any paired value is computed. P1's non-blind status recorded in the document.
2. Extend `scripts/blood_pseudobulk.R` to the TIL samples; the classification code is unchanged, only
   the sample filter moves. Self-test on a fixture first.
3. Run the paired test. 21 pairs primary; 26-pair sensitivity analysis for the genes where
   tumour cell counts allow.
4. **Independently: audit GSE226620** (§6 of `STAGE0_REENTRY.md`, with the D-11 rename). It
   cannot help the paired design — it has no blood — but it closes the open item and tests
   whether the 11 v 25 tumour-only contrast is worth anything.
5. Read PMID 41884853 before reporting `FCGR1A`.
