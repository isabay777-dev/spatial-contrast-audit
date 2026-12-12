# Verification of the two fixed models

12 December 2026. This is a follow-up to the [archived v2.0.0 software](https://doi.org/10.5281/zenodo.25130643). The [additional script](../recheck.py) and [aggregate output](recheck.json) were added to the GitHub repository after that release. The original predictions, evaluation cohort and analysis plan have not changed. All additional checks below are exploratory.

## Run the check

Use a checkout that includes recheck.py and the hash-verified [prefrontal table](../docs/EXTRACT.md) outside the repository. From the repository root in the reference scoring environment (CPython 3.12.16, NumPy 2.3.5), run

```sh
python3 -B -W error::RuntimeWarning recheck.py --input ../atlas/panel.tsv
```

The program verifies the input SHA-256 and checks decision counts against [the original comparison](../evidence/primary.json). No inputs leave the computer. The program prints aggregate results only. Keep the input table private. The dated reference output uses one BLAS thread. Floating-point roundoff can vary across systems.

## What was checked

A clean extraction of the software ZIP matched all 87 file checksums. The six synthetic tests passed. On the previously reconstructed 1,034,847 measured rows, compare.py reproduced the reference JSON byte for byte. The new computation reuses the mask and forecast functions in section.py. It calculates decisions and ranks separately, sorting standardized margins directly. These scores are monotone in the directional probabilities. There were no ties at the 10% cutoffs.

| Diagnostic | Patch | Inverse distance weighting |
|---|---:|---:|
| Unsupported calls at nominal 95% confidence | 9 of 95 | 0 of 14 |
| Failed decisions at a 10% quota per donor | 525 of 1,459 | 517 of 1,459 |
| Largest absolute prediction for the GABA-related panel | 0.433234 | 0.681890 |
| Absolute predictions reaching 0.5 for that panel | 0 of 3,693 | 20 of 3,693 |
| Panel selections by confidence at 10% | 0 | 29 |
| Panel selections by predicted magnitude at 10% | 0 | 31 |

**Donor resampling.** The pooled difference in failure rates was +0.5483 percentage points for Patch minus inverse distance weighting. A second implementation sampled multinomial donor multiplicities 100,000 times (seed 20261212). Its paired percentile interval was −0.1991 to +1.3324 points. The original 10,000-draw interval was −0.1978 to +1.3284. The additional draws check numerical stability. They contribute no new donors.

**Section choice.** We held all 45 donor groups fixed. Each of 10,000 draws chose one available section uniformly per group (seed 327036), used the same sections for both methods and applied the floored 10% quota to each selected section. The median difference was −0.40 points. The 2.5th and 97.5th percentiles were −2.33 and +1.19. Patch had fewer failures in 6,391 draws, equal counts in 1,496 and more in 2,113. These frequencies describe section selection among existing donors. They are neither a confidence interval nor a probability of superiority. The set of eligible cases, pooling and rounding all change when sections are restricted.

**Panel omission.** For a positive scale, a forecast with absolute mean below 0.5 cannot reach 95% probability of clearing the margin in the chosen direction. All Patch means for this panel were below 0.5 in magnitude. This explains the lack of threshold calls. A ranking has no such threshold. Ranking by magnitude alone also omitted this panel from the Patch list at 10%. Neither result identifies a biological cause.

**Fixed geometry.** For each panel on a complete disk, let a be the projected residual standard deviation and d the square root of the floored visible sample standard deviation. The uncalibrated scale is a × d. Because a is constant, multiplying by the root mean square of calibration residuals divided by a × d gives d times the root mean square of residuals divided by their own d. The factor a cancels. The script projects the covariance once per panel and folds the stored multiplier into that constant. The resulting scales matched the full calculation within 1e−12 across all 14,772 cases. This numerical check uses the fitted multipliers. It does not refit them. Calibration therefore precludes attributing a benefit to covariance modelling for this single geometry and linear contrast. Other shapes or other targets need separate checks.
