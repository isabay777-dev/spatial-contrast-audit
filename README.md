# Can a spatial prediction support a claim about a missing patch?

A benchmark for signed expression contrasts in spatial transcriptomics · version 2.0.0 · [Zenodo DOI 10.5281/zenodo.25130643](https://doi.org/10.5281/zenodo.25130643)

A predictor sees a ring of tissue surrounding a gap. If it reports higher expression on the right, how often do the hidden measurements support that direction **and** a minimum difference? The benchmark hides measured spots, excludes an extra ring and checks the answer against the original counts.

[Directional calls](figures/Fig1.pdf) · [Paired comparison](figures/Fig2.pdf) · [Selection figure](docs/Selection.pdf) · [Results for all 17 methods](evidence/TABLES.md)

## Try the experiment

Open [the offline illustration](demo/index.html) locally and switch between three possible hidden centres. The same visible ring can conceal a step, a flat region or the reverse pattern. To compute the predictions and check the supplied aggregate results, run the following command from this folder with Python 3.9 or newer.

```sh
python3 -B check.py
```

For the original functions and a reusable section-level test, use Python 3.12.16 with NumPy 2.3.5, the tested reference environment. The [input guide](docs/SECTION.md) explains how to use your own measured section without sharing any files.

```sh
python3 -B research/test_synthetic.py
python3 -B section.py --example
```

## Reproduce the main comparison

Follow the [prefrontal extraction guide](docs/EXTRACT.md) to reconstruct the evaluation table locally from the published records and 246 verified archives. Use an external directory for all study files. Then run the following command in the scoring environment.

```sh
python3 -B -W error::RuntimeWarning compare.py --input ../atlas/panel.tsv
```

This evaluates two fixed models from the supplied [coefficients](demo/interior.json). It computes the threshold outcomes, the ranking within each donor, the panel counts, selection overlap and paired confidence interval. Results are aggregate JSON. The [reference output](evidence/primary.json) uses 10,000 resamples of whole donor keys. The script omits a risk interval when no failures are observed because the empirical bootstrap then has no variation. A single synthetic example has no ranking slots after rounding.

Recreate the two plots with `python3 -B figures/plots.py` using ReportLab 4.4.9. Read the [captions](figures/captions.md) for the distinction between the planned comparison and exploratory checks. The plotting inputs include analyses beyond the primary two-model command. The larger 17-method refit has [additional input requirements](research/INPUTS.md).

## Verify the decisions a second way

The [follow-up check](analysis/RECHECK.md) uses the same forecasts, an alternative implementation of the ranking rule and 100,000 paired donor resamples. It also tests how selecting one section per donor changes the comparison and why the GABA-related panel was absent. This addition is available on the main branch after v2.0.0.

## Measured results

The reserved prefrontal series [GSE313918](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE313918) supplied 246 sections from 45 donor keys. Four panels in 3,693 hidden disks gave 14,772 contrast opportunities. A claim needs a measured difference of at least 0.5 log₂ units in the selected direction to count as supported. A smaller difference or a strong reversal counts as a failure.

| Expanded fit | Calls at nominal 95% confidence | Unsupported among calls | Unsupported at equal workload |
|---|---:|---:|---:|
| Conditional Gaussian field (Patch) | 95 | 9 | 525 / 1,459 |
| Inverse distance weighting (IDW) | 14 | 0 | 517 / 1,459 |

The equal workload selects the highest-ranked 10% per donor, rounding down. **The difference was +0.55 percentage points** for Patch minus IDW with a paired 95% donor-bootstrap interval of −0.20 to +1.33. This leaves the advantage unresolved. Fourteen calls cannot establish zero underlying risk.

The [exploratory follow-up](analysis/README.md) found 1,386 shared decisions with identical directions. The methods each had 73 unique selections. Patch selected no GABA-related contrast, even though 753 of 3,693 measurements reached the absolute margin. Aggregate error can conceal a gap in what gets reported.

## Inspect the evidence

- [Methods and limitations](docs/METHODS.md) covers all 12 spatial rules and predictors, five general-language controls, and the three fits. Read the historical [original](docs/PROTOCOL.md), [expanded](docs/EXPANDED.md) and [density](docs/DENSITY.md) plans in that order. Role names and relative paths in those records refer to the original study workspace.
- [Numerical tables](evidence/atlas_comparison.tsv) contain three views of the same held-out cohort. [Calibration swap](evidence/Atlas_crossed.tsv) holds the predictors fixed. The post-test breakdown is descriptive.
- [Research pipeline](research/README.md) contains the model source, independent checks and replay instructions. A clean local replay matched 241 numerical hashes, 17 design checks and two rendered summaries. Full replay needs [51 external inputs](research/INPUTS.md). Source downloads and generation of the language-model response tables are outside that replay.
- [Data and credits](docs/DATA_AND_RIGHTS.md) explains the scope of this software release, privacy and AI assistance. No human study tables, linked records, case predictions or language-model weights are included.

These tests concern artificially hidden expression measurements. They do not establish anatomical boundaries, clinical utility or performance in naturally damaged tissue.

## Citation and reuse

Issabay Yesmagambetov (2026). *Spatial contrast audit for masked spatial transcriptomics*, version 2.0.0 [Computer software]. Zenodo. [https://doi.org/10.5281/zenodo.25130643](https://doi.org/10.5281/zenodo.25130643). See [CITATION.cff](CITATION.cff).

Original code uses the [MIT licence](LICENSE). Original documentation and figures use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Study materials and third-party works retain their own terms. Please credit the relevant [data sources](docs/DATA_AND_RIGHTS.md).
