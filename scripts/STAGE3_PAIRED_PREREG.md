# Stage 3 — paired compartment analysis, pre-registration

**Frozen 2026-12-12, before any paired value was computed.** What existed when this was written:
per-patient *cell counts* and *detection rates* from the Stage 1 audit, and the *blood-only*
pseudobulk from Stage 2. **No tumour pseudobulk value, no paired difference, and no paired test
statistic existed for any gene.** Nothing below may change after the first run; a change goes in
`CHANGELOG.md` as a deviation stating, first, the direction it moves the result.

Governing documents: `STAGE0_RESCOPE.md` (why this design), `STAGE2_BLOOD_PREREG.md` (the
conventions reused), `STAGE1_CHECKPOINT.md` (the counts this rests on).

---

## 1. Why this analysis exists

Three cohorts failed the recoverability gate, each for a different identified reason, and in
none of them did HPV status explain myeloid recovery (`STAGE1_CHECKPOINT.md` §11.5). The Stage 2
blood test then returned a bounded null whose bound (d = 1.30) sits far above the effects present
(|d| ≤ 0.37).

**The limiting factor was the statistic, not the data.** GSE139324 holds tumour *and* blood from
the same 26 patients, and Stage 2 used only the blood, discarding the pairing.

## 2. Question and unit of analysis

**Within a patient, does Fcγ receptor expression differ between the circulating myeloid
compartment and the tumour-infiltrating myeloid compartment in HNSCC?**

- **Unit: the patient.** Each patient contributes one paired difference per gene.
- Framed as **compartment**, not cell identity. `CHANGELOG.md` D-1 forbids monocyte-versus-
  macrophage claims, and single-cell expression cannot resolve ontogeny — a tumour myeloid cell
  may be recruited or resident. The claim is about two compartments sampled from one patient.
- Cohort: GSE139324 only. The 11 healthy-donor samples are a reference, not an arm.

## 3. Statistic

Per patient, per compartment, per gene, using the **frozen marker rules of `STAGE0.md` §3.2 and
the pseudobulk recipe of `STAGE2_BLOOD_PREREG.md` §3**, both unchanged:

1. Classify cells; keep those with ≥ 200 detected symbols.
2. Sum raw counts across the patient's myeloid cells of that compartment.
3. CPM on the **full-transcriptome** pseudobulk total, then `log2(CPM + 1)`.
4. **Paired difference = tumour − blood.** Positive means higher in tumour.

**Inclusion rule: ≥ 100 myeloid cells in BOTH compartments.** From Stage 1 counts that gives
**21 complete pairs (17 HPV−, 4 HPV+)**. A patient missing either side contributes nothing and is
reported as excluded, never as zero.

## 4. Test and error control

- **Exact Wilcoxon signed-rank, two-sided, α = 0.05.** At n = 21 the smallest attainable
  two-sided p is **9.54 × 10⁻⁷**.
- **BH across the 3 primary genes** (`FCGR1A`, `FCGR2A`, `FCGR3A`). `FCGR2B` is tested
  separately and is **not** pooled into that correction.
- **Effect size:** `dz`, the standardised mean paired difference, with the matched-pairs
  rank-biserial correlation. Sign convention stated in output: **positive = higher in tumour.**
- **Reporting duty R0.2:** for any non-significant result, report the minimum detectable `dz`.

### 4.1 Magnitude floors — AMENDED 2026-12-12, before any real paired value was computed

Found during the fixture self-test, on synthetic data only. See `CHANGELOG.md` D-14.

**The signed-rank test responds to consistency of sign, not to magnitude.** Twenty-one patients
all shifting the same way by 0.05 log2CPM return p = 9.54 × 10⁻⁷ — the smallest p this design can
produce — for a change of under 4%. Any systematic technical difference between the two
compartments (sort efficiency, dissociation, ambient RNA, CPM compositionality) produces exactly
such a consistent small shift. **Significance alone therefore cannot establish a compartment
difference in this design.** And `dz` is no safeguard: when the between-patient variance of the
difference is tiny, `dz` *explodes* rather than shrinking, reporting a trivial change as an
enormous effect.

Two floors are therefore added, on the raw `log2(CPM+1)` scale, **chosen on principle and not
fitted to anything observed**: the literature these predictions rest on describes FcγRIII as
"high" versus "low" between compartments (Bruggeman 2019), i.e. qualitative severalfold language,
and two-fold is the conventional minimum for calling an expression change substantive.

| \|mean paired difference\| | Reported as |
|---|---|
| ≥ **1.0** log2CPM (≥ 2-fold) | **substantive**, if also BH-significant |
| 0.5 to 1.0 | **statistically consistent but small** — the magnitude must be stated in the same sentence as the p-value |
| < **0.5** (< 1.41-fold) | **trivial, whatever the p-value**, and explicitly flagged as likely technical |

**`dz` is flagged unreliable whenever \|dz\| > 10**, which indicates degenerate between-patient
variance rather than a large effect.

**P4 is correspondingly tightened:** it requires **both** \|dz\| ≥ 0.8 **and** \|mean difference\|
≥ 1.0 log2CPM. This makes P4 strictly harder to satisfy than when first written, so the amendment
cannot manufacture a successful prediction.

**Power, computed before the run:**

| n pairs | dz = 0.5 | dz = 0.8 | dz = 1.0 | min detectable dz at 0.80 power |
|---|---|---|---|---|
| **21 (primary)** | 0.56 | **0.92** | 0.99 | **0.70** |
| 26 (sensitivity) | 0.67 | 0.97 | 1.00 | 0.60 |
| 17 (HPV− only) | 0.46 | 0.85 | 0.96 | 0.75 |

For comparison the Stage 2 unpaired design needed **d = 1.30**. The paired design is close to
twice as sensitive on the same patients.

## 5. Predictions, with their evidential status declared

The Stage 2 pre-registration had to **decline** a directional prediction. These are grounded in
published work, and each is labelled by whether I could already have seen its answer.

**P1 — `FCGR3A` higher in tumour than blood. Status: CONFIRMATORY, not blind.**
Tissue-resident macrophages express high FcγRIII "in direct contrast with the low expression on
blood monocyte-derived macrophages" (Bruggeman et al. 2019, *PLoS ONE*).
**I have already seen this direction in this data** — Stage 1 detection rates were 0.368 in
tumour myeloid versus 0.249 in blood monocytes. The paired test and the statistic are new, but
the direction was not hidden from me. **P1 cannot count as a successful blind prediction.**

**P2 — `FCGR2B` higher in tumour than blood. Status: BLIND.**
TAMs are "FcγRIIb-bright relative to healthy tissue counterparts", with hypoxia driving `FCGR2B`
through HIF and AP-1 (Hussain et al. 2022, *J Exp Clin Cancer Res*). **I have not looked at
tumour `FCGR2B` in any cohort.**

P2 also decides whether this project can ever address its original subject. `FCGR2B` detection in
blood monocytes is **0.041**, at the floor, which is why no activating:inhibitory ratio was
reportable at Stage 2. **If P2 holds, the inhibitory arm becomes measurable in the compartment
where it matters and the *balance* framing becomes testable for the first time.** If P2 fails and
tumour `FCGR2B` detection stays below 0.10, the balance framing is abandoned for this dataset and
that is reported as a result, not a technical note.

**P3 — `FCGR1A`: no direction predicted.** Bruggeman reports FcγRI "highly variable" across
tissues. PMID 41884853 (*Front Immunol* 2026) concerns CD64/`FCGR1A` on monocytes in HNSCC and
**must be read before `FCGR1A` is reported**; it is deliberately unread now so it cannot shape
this prediction.

**P4 — magnitude. At least one of `FCGR3A`/`FCGR2B` shows |dz| ≥ 0.8 AND |mean difference|
≥ 1.0 log2CPM** (the conjunction added 2026-12-12 by the §4.1 amendment, which makes P4 harder,
not easier).**
Stated in the form that worked at Stage 2, and deliberately the **opposite** of the Stage 2
prediction, so one outcome cannot satisfy both. Compartment effects on myeloid phenotype should
exceed the between-patient HPV effects that returned null. Falsifiable; the script must print a
notice if no gene reaches it.

## 6. What this design cannot do

**The HPV × compartment interaction is not answerable.** Only **4 HPV+ patients** have complete
pairs; power is ~0.00 at any plausible effect. **HPV is a declared-underpowered descriptive
stratifier: reported, never tested.** No p-value for an HPV comparison or interaction may appear
in this arm's output.

The original proposal's question is therefore **not rescued by this design — it is replaced.**
Stage 1 and Stage 2 stand as its answer, with the cohort required to settle it quantified at
~250–285 patients (`STAGE2_BLOOD_CHECKPOINT.md` §4).

**Other limitations, to appear with every result:**

1. **CD45-sorted cohort.** This is the CD45+ myeloid compartment; FcγR on non-immune cells is
   invisible, and the sort itself may differ in efficiency between tumour and blood.
2. **Compartment is not ontogeny** (§2).
3. **A paired difference is not causal.** Tumour and blood myeloid cells are not the same cells
   followed over time; this is a cross-sectional contrast between two compartments.
4. **One cohort, one site, no replication.** GSE182227 and GSE226620 have no blood.
5. Smoking, age and stage are absent from the GEO records.
6. **Tumour samples carry the anatomy problem of §2.2.** Because the primary test is *within*
   patient, subsite cannot confound the paired difference — each patient is their own control.
   This is the one confound the design genuinely removes.

## 7. Pre-registered interpretation rules

| Outcome | How it is reported |
|---|---|
| Primary gene significant after BH, \|dz\| ≥ 0.8, \|mean diff\| ≥ 1.0 | A compartment difference in that receptor, with §6 limitations in the same sentence |
| Significant but \|mean diff\| < 0.5 | **Trivial, flagged as likely technical.** Not a compartment difference, whatever the p-value (§4.1) |
| Significant with \|mean diff\| 0.5–1.0 | Consistent but small; magnitude quoted beside the p-value |
| Nothing significant | **Bounded null** at the R0.2 dz, never "no difference" |
| P2 holds and tumour `FCGR2B` detection ≥ 0.10 | The activating:inhibitory balance becomes reportable; a ratio may then be computed **as a secondary outcome only**, with both detection rates quoted |
| P2 fails or detection < 0.10 | The balance framing is **abandoned for this dataset** and reported as such |
| P4 fails (no gene reaches \|dz\| ≥ 0.8) | Recorded as a falsified prediction in `CHANGELOG.md`, with the observed maxima |
| Fewer than 21 complete pairs found | **Stop and reconcile against Stage 1 before testing.** A different pair count means the classification or inclusion rule behaved differently than Stage 1 recorded |

## 8. What must not happen

- No threshold here may move after the first output exists.
- No HPV test in this arm.
- No cell type beyond myeloid. NK has 13 blood/unknown tumour pairs and B and ASC fail in blood;
  adding any of them is a new hypothesis needing its own pre-registration.
- No gene beyond `FCGR1A`/`FCGR2A`/`FCGR3A`/`FCGR2B`. `FCGR2C`, `FCGRT` and the glycosylation
  genes are excluded.
- The B-cell asymmetry noted in `STAGE2_BLOOD_CHECKPOINT.md` §5 may not be tested on this data.

## 9. Execution

1. `scripts/paired_pseudobulk.R` — extends the Stage 2 extractor to TIL samples. Classification
   code unchanged; only the sample filter moves. **Computes no test.**
2. `scripts/paired_test.py` — applies §3–§5. Thresholds hard-coded, not parameters.

Both self-tested on synthetic fixtures before being run on real data.
