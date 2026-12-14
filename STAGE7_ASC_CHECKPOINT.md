# Stage 7 checkpoint — glycosylation machinery in sorted B-cell populations

**Two outcomes. The sort-verification gate FAILED as frozen, and expectation 1 was FALSIFIED.
The second does not depend on the first.** Descriptive throughout; no p-value computed (§0).

## 1. The gate failed — on a threshold I chose badly

§2 expectation 2 required all four identity controls above 100 CPM in every ASC sample.
`SDC1` came in at **85 CPM (influenza PBMC) and 86 CPM (LN1)**. Gate verdict: **UNVERIFIED.**

The other three controls are unambiguous in all five ASC samples: `XBP1` 2,060–5,146,
`MZB1` 2,064–3,650, `PRDM1` 361–736 CPM. These are plasma cells.

**The fault is the threshold, not the data.** `SDC1`/CD138 is a surface protein marker that is
routinely low and variable at transcript level; applying a flat 100 CPM floor to it was a poor
choice, made before looking. Logged as `CHANGELOG.md` D-25.

**The gate verdict is not overridden here.** Relaxing a threshold after seeing it fail is the
move this project refuses, and it would license interpretation, so it gets more scrutiny rather
than less. What follows is reported as data under a failed verification gate, and §2 of this
checkpoint stands independently of it.

## 2. Expectation 1 is falsified — ASCs carry LESS glycan-elaboration machinery, not more

This holds regardless of §1, because it rests on the three clean identity controls and on the
enzyme values themselves.

Median CPM by cell state:

| Gene | ASC | GC | activated | direction |
|---|---|---|---|---|
| `ST6GAL1` | **519** | **1,430** | 754 | ASC lowest |
| `B4GALT1` | 41 | 74 | 136 | ASC lowest |
| `MGAT5` | 2.8 | 27 | 58 | ASC lowest, 20-fold |
| `MGAT4A` | 11 | 49 | 54 | ASC lowest |
| `MAN2A2` | 26 | 38 | 68 | ASC lowest |
| `MAN2A1` | 34 | 56 | 59 | ASC lowest |
| `MGAT3` | 4.8 | 8.8 | 7.9 | ASC lowest |
| `FUT8` | 57 | 35 | 62 | flat |
| `MGAT1` | **257** | 188 | 166 | **ASC highest** |
| `B4GALT2` | 19 | 3.5 | 11 | ASC highest |
| `SLC35C1` | 26 | 9.9 | 16 | ASC highest |

**I predicted ASCs would show higher glycosylation machinery than GC and activated B cells,
reasoning from their expanded secretory apparatus. Nine of thirteen genes run the other way.**

> **QUALIFIED 2026-12-14 by `GLYCAN_EVIDENCE_MATRIX.md`.** The "nine of thirteen" count includes
> `MGAT4A` and `MGAT5`, which the matrix demotes because IgG Fc glycans are biantennary, and
> `MGAT3`, which is too low to interpret. **It must not be presented as a coordinated reduction in
> IgG Fc glycosylation machinery.** On the Fc-relevant panel only — `FUT8` 57/35/62, `B4GALT1`
> 41/74/136, `ST6GAL1` 519/1430/754, `MGAT1` 257/188/166, `MAN2A1` 34/56/59, `SLC35A2` 34/45/31,
> `SLC35C1` 26/9.9/16 (ASC/GC/activated CPM) — `B4GALT1`, `ST6GAL1` and `MAN2A1` are lower in ASCs,
> `MGAT1` and `SLC35C1` higher, `FUT8` and `SLC35A2` flat. The directional contrast is weaker than
> the original count implied.

The pattern is coherent rather than noisy. `MGAT1`, which *initiates* complex N-glycan
processing, is highest in ASCs. Almost every enzyme that *elaborates* the glycan downstream —
branching (`MGAT4A`, `MGAT5`), galactosylation (`B4GALT1`), sialylation (`ST6GAL1`), mannose
trimming (`MAN2A1/2`) — is lowest in ASCs. `SLC35C1`, the GDP-fucose transporter, is highest,
while `FUT8` itself is flat.

So antibody-secreting cells look configured to start glycan processing and not finish it. That is
a different claim from the one §2 predicted, and it is the more interesting of the two.

**`ST6GAL1` in LN1 is an outlier worth naming:** 44,301 counts against 9,623–13,083 in the other
four ASC samples. Any summary of sialylation capacity here is sensitive to that one sample.

## 3. What Stage 7 added over Stage 6

The justification for this stage holds. **`FUT8` 734–2,150 counts and `ST6GAL1` 9,623–44,301 in
every ASC sample**, against scRNA-seq detection of 0.028 and 0.053 where both were declared not
evaluable. Five enzymes Stage 6 could not reach are measured here, in the cells that make IgG.

## 4. Limits

1. **No test, no p-value** (§0). Four sites per state; smallest attainable p would be 0.125.
2. **Sort verification failed as frozen** (§1).
3. **Enzyme transcript is not glycan.** Measuring `FUT8` well does not measure core fucosylation.
   This is unchanged by anything above.
4. **No HPV comparison exists** — every HNSCC sample here is HPV+.
5. The influenza-PBMC and naive samples are n = 1 each: context, not controls.
6. **The two-sided framework remains conceptual** — different patients, cohorts and assays from
   the Stage 3 myeloid result. No ligand-receptor inference is made or implied.
