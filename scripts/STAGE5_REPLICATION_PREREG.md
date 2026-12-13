# Stage 5 — replication of the `FCGR2B` compartment shift, pre-registration

**Frozen 2026-12-12, before GSE309368 was downloaded beyond the 5 files inspected for format
(`STAGE5_REPLICATION_SEARCH.md` §4).** No pseudobulk value and no paired statistic exists for any
GSE309368 patient.

**This is a genuine confirmatory test**, unlike Stage 4: independent data, independent patients,
and a direction fixed in advance by Stage 3. It is the first confirmatory prediction in this
project.

## 1. The prediction

**`FCGR2B` is higher in tumour myeloid cells than in the same patient's blood myeloid cells.**
Stage 3: +3.199 log2 (9.18-fold), 21/21 patients, dz = +3.48.

Secondary, same direction as Stage 3: `FCGR2A` up (+0.851), `FCGR3A` **down** (−0.715). `FCGR1A`
no prediction (it was non-significant and trivial).

## 2. Cohort and design

GSE309368: **8 oral cavity SCC patients**, treatment-naive, paired. **Blood = low-density fraction
only** (PBMC-equivalent); the high-density granulocyte fraction is excluded. **Tumour = CD45+**,
matching GSE139324. Healthy donors are a reference, not an arm.

Unchanged from Stage 3: patient is the unit; frozen classifier (`MONO_MAC = LYZ+ AND (CD68+ OR
CD14+)`); 200-gene floor; sum-then-CPM-once pseudobulk; ≥ 100 myeloid cells in **both**
compartments; exact Wilcoxon signed-rank two-sided; BH across the three activating genes with
`FCGR2B` separate; the D-14 magnitude floors (≥ 1.0 log2 substantive, < 0.5 trivial, `dz`
unreliable above 10).

**Nothing in the classifier or the floors may be changed for this cohort.** A replication run with
different cell definitions is not a replication (`CHANGELOG.md` D-19).

## 3. THE GATE — pre-registered before download

**The replication is evaluable only if ≥ 6 of the 8 patients reach ≥ 100 myeloid cells in BOTH
compartments** under the unchanged classifier and floor.

**Below 6: report `NOT EVALUABLE`. Never "failed replication".** At n = 5 the smallest attainable
two-sided p is **0.0625**, so the test cannot return a significant result whatever the data.

| evaluable pairs | status |
|---|---|
| ≥ 6 | proceed; power ≥ 1.00 at the Stage 3 effect |
| 5 or fewer | **NOT EVALUABLE** — stop, report the counts, make no claim either way |

The §4.2 preview measured 2 myeloid cells in each of two tumours and 301 in a third. **The gate is
expected to be tight and may well fail.** That expectation is recorded here so that failing it is
an outcome, not a disappointment to be argued around.

## 4. Interpretation

| Outcome | Reported as |
|---|---|
| `FCGR2B` significant, same direction, \|mean diff\| ≥ 1.0 | **Replicated.** The first independent confirmation in this project |
| `FCGR2B` significant, **opposite** direction | **Contradicted.** Reported as prominently as a success would be |
| Not significant with ≥ 6 pairs | **Failed to replicate**, bounded at the R0.2 minimum detectable dz |
| Fewer than 6 pairs | **NOT EVALUABLE** (§3) |
| Significant but \|mean diff\| < 0.5 | **Trivial**, whatever the p-value (D-14) |

Because oral cavity SCC is predominantly HPV−, a replication here shows the shift is **not
HPV-driven**. That is the one HPV-related claim this project may make, and only on replication.

## 5. Limitations specific to this cohort

1. **Sorting is asymmetric** — blood CD11b+, tumour CD45+ — where GSE139324 was CD45+ on both
   sides. A different confound, not an absent one.
2. **The matrices are not cell-called** (exactly 10,000 barcodes each) and depth varies ~4,000-fold,
   so the 200-gene floor does the cell calling (§4.1 of the search document).
3. 8 patients at most, one site, HPV status not individually reported.
4. All Stage 3 limitations carry over: transcript is not protein, compartment is not ontogeny,
   cross-sectional.

## 6. Execution

1. `scripts/h5_to_mtx.py` — converts each `.h5` to MatrixMarket plus `genes.tsv.gz` and
   `barcodes.tsv.gz`, named `GSM*_HNSCC_<n>_(PBMC|TIL)_*` so the audited pipeline reads it.
   **Converting the data rather than editing the audited script is the D-11 lesson.**
2. `scripts/paired_pseudobulk.R` — run **unchanged** apart from an added optional argument for the
   expected patient count (default 26, so GSE139324 behaviour is byte-identical).
3. `scripts/paired_test.py` — unchanged.
