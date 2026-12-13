# Stage 6 checkpoint — N-glycan processing in the myeloid compartment

**Verdict: no coherent three-gene shift. One gene moves substantively enough to report;
the other two do not.** Exploratory and non-blind throughout (`STAGE6_GLYCO_PREREG.md` §0).

**This says nothing about IgG Fc glycosylation** (§1 of the pre-registration). It measures
transcript abundance of glycan-processing enzymes in myeloid cells.

## Result, 21 pairs, tumour − blood

| Gene | mean diff | fold | dz | p (BH) | patients up | magnitude verdict |
|---|---|---|---|---|---|---|
| `MAN2A1` | **−0.650** | 1.57× down | −1.46 | **2.0 × 10⁻⁵** | **1/21** | consistent but small |
| `MGAT1` | +0.354 | 1.28× up | +0.90 | 2.0 × 10⁻⁴ | 17/21 | **trivial** |
| `B4GALT1` | −0.162 | 1.12× down | −0.34 | 0.272 | 9/21 | **trivial**, not significant |

All three moved in the directions specified in §4, but **those directions were visible before
testing, so none counts as a successful prediction.** §6 required all three significant with
\|diff\| ≥ 0.5 to call a coherent shift. `B4GALT1` is not significant and `MGAT1` is trivial, so
**the coherent-pattern outcome was not reached.** Reported per gene, nothing inferred beyond.

**The pre-registration's own expectation held.** §5 recorded in advance that all three differences
sat below the substantive floor and that *trivial* was the likely verdict. Two of three came back
trivial.

**`MAN2A1` is the one real signal.** Down in **20 of 21 patients** at 1.57-fold. Alpha-mannosidase
II trims mannose during complex N-glycan maturation, so lower `MAN2A1` is consistent with
less-complete processing in tumour myeloid cells. On its own, one enzyme does not establish a
glycan phenotype.

## Not evaluable

`FUT8`, `ST6GAL1`, `MGAT2`, `MAN2A2`, `MGAT3` — detection below 0.10 in one or both compartments
(`MGAT3` effectively absent at 0.000/0.002). **Reported as not evaluable, never as null.**

**`FUT8` is among them, and it is the gene that matters most for IgG effector function** —
core fucosylation is the single strongest determinant of FcγRIIIa-mediated killing. At 0.028
detection in blood it cannot be tested here. Any report of this stage must say so.

## Limits

1. Exploratory, on the generating data; directions non-blind (§0).
2. **Transcript is not enzyme activity, and enzyme activity is not a glycan.** Both gaps open.
3. Five of eight enzymes untestable, including the most important one.
4. Carries every Stage 3 limitation: CD45-sorted, compartment is not ontogeny, cross-sectional,
   one cohort, no HPV comparison (4 HPV+ pairs).

## Where this leaves the glycosylation objective

The original proposal promised IgG Fc glycosylation. **That is not deliverable from single-cell
RNA-seq**: Fc glycans are built by plasma cells, which failed every gate here, and glycan
structures need mass spectrometry on purified IgG. What this project can say is that one
glycan-processing enzyme is consistently lower in tumour myeloid cells, in the same patients and
compartment as the `FCGR2B` result.

**The project title should change accordingly** — the IgG Fc glycosylation claim is not supported.
