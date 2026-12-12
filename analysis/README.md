# Which contrasts consumed the decision budget?

**Exploratory analysis after inspection of the full test · 12 December 2026.** The reserved prefrontal cohort contains 14,772 panel contrasts on 246 sections from 45 donor keys. All fits use those same measurements. Similar overall error rates may hide differences in **which measurements a method selects**. See the [selection figure](../docs/Selection.pdf).

## Most choices coincide

For each donor, rank nonzero forecasts by confidence that the signed contrast reaches 0.5 log₂ units and take the top 10%, rounding down. Each method filled 1,459 slots in total. This ranking has no 95% admission threshold. Predictions are supported if measurements clear the margin in the chosen direction. A weak measurement falls strictly inside the margin. An opposite measurement clears it in the other direction.

| Expanded model selections | Selected | Supported | Weak | Opposite | Unsupported |
|---|---:|---:|---:|---:|---:|
| Shared by Patch and inverse-distance weighting (IDW) | 1,386 | 910 | 462 | 14 | 476 |
| Patch only | 73 | 24 | 49 | 0 | 49 |
| IDW only | 73 | 32 | 40 | 1 | 41 |

The models shared **95.0% of each list** and agreed on the sign throughout the intersection. All eight excess Patch failures arose on the 73 slots per method that differed. These are different measured cases, so their error fractions cannot be interpreted as a paired comparison on identical contrasts. Before expansion, the two methods shared 1,302 selections and each had 157 exclusive choices, with 100 failures unique to Patch and 99 unique to IDW. [Complete intersection table](../evidence/intersection.tsv)

## The panel mix matters

| Panel | Measured contrasts reaching either margin | Patch selected | Patch supported | IDW selected | IDW supported |
|---|---:|---:|---:|---:|---:|
| Myelin | 842 | 672 | 447 | 630 | 435 |
| Synaptic | 717 | 383 | 232 | 380 | 232 |
| Astroglial | 818 | 404 | 255 | 420 | 267 |
| GABA-related | 753 | 0 | 0 | 29 | 8 |

Each panel had 3,693 eligible contrasts. The budget omitted all GABA-related contrasts for expanded Patch despite 753 measurements reaching the absolute margin. Its selective precision for that panel is undefined. IDW selected 29, including 21 weak measurements. Neither method made a 95% claim on this panel. The data establish neither anatomical features nor the biological or technical origin of the measured variation. [Panel counts](../evidence/panel_mix.tsv)

**A calibration effect can masquerade as a change in spatial accuracy.** IDW point forecasts and their order within every donor and panel were identical before and after expansion. The panel-specific uncertainty multipliers changed. The resulting confidence ranking allocated slots differently for 30 donors and replaced 60 of 1,459 selected contrasts. Failures moved from 522 to 517. With either fit's donor-by-panel allocation fixed for both versions, the two IDW rankings returned the same cases.

## Counterchecks

- **Donor influence.** Expanded Patch had fewer failures for 8 donors, more for 15 and the same count for 22. Its pooled excess was +0.55 percentage points (paired 95% donor-bootstrap interval −0.20 to +1.33). Equal donor weighting gave +0.81 points (−0.11 to +1.73). Omitting one donor at a time gave +0.42 to +0.69 points. This deletion range measures single-donor influence. It is narrower than uncertainty under donor resampling and cannot establish superiority or equivalence. [Stability table](../evidence/stability.tsv)
- **Hold allocation fixed.** Give both expanded methods the number of slots Patch chose for every donor and panel, then rank within each panel. Patch incurred 525 and IDW 519 failures. Using IDW's allocations gave 525 and 517. Differences in the mix of panels alone do not account for the whole gap.
- **Require balanced representation.** Split each donor's quota as evenly as possible among the four panels. For a remainder, enumerate all equally probable subsets of panels receiving one extra slot and assign the same subset to both methods. Expected failures increased to 653 for Patch and 657 for IDW. Across all admissible allocations of the remainders, the range of the Patch-minus-IDW failure count was −15 to +6. This is a deterministic sensitivity range, not a confidence interval. The changed objective trades overall success for broader representation. [Allocation checks](../evidence/allocation.tsv)

## Interpretation

Lead with selection and uncertainty. Show shared and exclusive choices beside unsupported fractions and report panel-specific opportunity counts. Keep the original protocol as the primary comparison. The balanced allocation is a post-test stress check. A follow-up should specify whether a user needs broad coverage of each panel or the highest possible aggregate success before opening outcomes on new donors. The analysis cannot support a general claim that more training data improved prediction.

## Reproduction and scope

Use Python 3.10+ and NumPy. The input directory must contain the original sealed results and replay manifest. Run from the repository root after the [private replay](../research/README.md).

```sh
python3 -B analysis/selection.py /private/work/new-run/v2 --output /private/work/new-analysis
```

The required `--output` path saves the five TSV files outside the source tree. The script makes no network requests and imports no fitting or scoring code. It checks [19 input hashes](input_hashes.tsv) against [the numerical manifest](../research/expected.sha256), verifies case alignment across three fits, reconstructs 270 donor-method quotas, verifies 24 panel rows and reproduces five paired differences and their 10,000-resample percentile intervals. The same donor draws are used for both methods. Ties use stable case order. No ties crossed a main quota cutoff, and a second ordering by the untransformed Gaussian score reproduced each selected list.

In the tables `Atlas` denotes original development, `BigAtlas` expanded development, and `DenseAtlas` the higher-density training sensitivity. Positive differences indicate more failures for the first named rule. The intersection table repeats the shared rows by method for comparison. Do not add those rows together. All exported tables contain aggregate results only.
