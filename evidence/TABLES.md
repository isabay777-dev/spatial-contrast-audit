# Primary-mask comparison by fit

These are overlapping views of the same 45 people as identified by the source. Do not add the rows as independent evidence. Calls use the one-sided 95% rule. Risk is undefined with zero calls. The last two columns use a separate ranking budget, where a missing direction costs a slot. The visible mean cannot predict a direction. See [numeric tables](atlas_comparison.tsv) for paired denominators and uncertainty and [the method notes](../docs/METHODS.md) for limitations.

## Expanded development

Each method received 14,772 panel contrasts. The ranking budget was 1,459 slots after per-donor rounding.

| Method | Calls | Unsupported | Opposite | Risk | 95% interval coverage | MAE | Failed slots | Failure at 10% budget |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Mean | 0 | 0 | 0 | — | 96.8% | 0.328 | NA | — |
| IDW | 14 | 0 | 0 | 0.0% | 97.2% | 0.261 | 517 | 35.4% |
| Plane | 5 | 0 | 0 | 0.0% | 97.2% | 0.262 | 526 | 36.1% |
| Harmonic | 37 | 3 | 0 | 8.1% | 97.0% | 0.283 | 601 | 41.2% |
| GP | 3 | 1 | 0 | 33.3% | 97.1% | 0.280 | 607 | 41.6% |
| Patch | 95 | 9 | 0 | 9.5% | 97.1% | 0.265 | 525 | 36.0% |
| Neighbors | 474 | 91 | 2 | 19.2% | 97.0% | 0.380 | 578 | 39.6% |
| Huber | 9 | 2 | 0 | 22.2% | 97.0% | 0.262 | 520 | 35.6% |
| Spline | 147 | 58 | 6 | 39.5% | 96.8% | 0.386 | 827 | 56.7% |
| BandMean | 194 | 27 | 0 | 13.9% | 96.6% | 0.371 | 608 | 41.7% |
| JointRidge | 40 | 4 | 0 | 10.0% | 97.6% | 0.266 | 527 | 36.1% |
| Trees | 0 | 0 | 0 | — | 97.7% | 0.266 | 547 | 37.5% |
| LFM | 0 | 0 | 0 | — | 96.8% | 0.390 | 1402 | 96.1% |
| Qwen | 0 | 0 | 0 | — | 96.8% | 0.324 | 919 | 63.0% |
| DeepSeek | 0 | 0 | 0 | — | 96.8% | 0.328 | 916 | 62.8% |
| Ministral | 0 | 0 | 0 | — | 97.0% | 0.295 | 633 | 43.4% |
| Gemma | 0 | 0 | 0 | — | 96.8% | 0.334 | 1041 | 71.4% |

## Original development

Each method received 14,772 panel contrasts. The ranking budget was 1,459 slots after per-donor rounding.

| Method | Calls | Unsupported | Opposite | Risk | 95% interval coverage | MAE | Failed slots | Failure at 10% budget |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Mean | 0 | 0 | 0 | — | 91.6% | 0.328 | NA | — |
| IDW | 108 | 12 | 0 | 11.1% | 92.0% | 0.261 | 522 | 35.8% |
| Plane | 81 | 13 | 0 | 16.0% | 91.5% | 0.262 | 526 | 36.1% |
| Harmonic | 186 | 36 | 1 | 19.4% | 92.0% | 0.283 | 594 | 40.7% |
| GP | 235 | 41 | 2 | 17.4% | 92.2% | 0.282 | 576 | 39.5% |
| Patch | 168 | 18 | 0 | 10.7% | 91.3% | 0.261 | 523 | 35.8% |
| Neighbors | 784 | 180 | 4 | 23.0% | 93.9% | 0.380 | 568 | 38.9% |
| Huber | 90 | 14 | 1 | 15.6% | 91.0% | 0.262 | 531 | 36.4% |
| Spline | 346 | 139 | 12 | 40.2% | 92.9% | 0.386 | 786 | 53.9% |
| BandMean | 626 | 161 | 2 | 25.7% | 92.7% | 0.371 | 606 | 41.5% |
| JointRidge | 65 | 3 | 0 | 4.6% | 89.9% | 0.277 | 610 | 41.8% |
| Trees | 0 | 0 | 0 | — | 90.0% | 0.277 | 660 | 45.2% |
| LFM | 0 | 0 | 0 | — | 91.4% | 0.390 | 1406 | 96.4% |
| Qwen | 0 | 0 | 0 | — | 91.3% | 0.324 | 976 | 66.9% |
| DeepSeek | 0 | 0 | 0 | — | 91.5% | 0.328 | 941 | 64.5% |
| Ministral | 0 | 0 | 0 | — | 91.3% | 0.295 | 697 | 47.8% |
| Gemma | 0 | 0 | 0 | — | 91.2% | 0.334 | 1068 | 73.2% |

## Higher-density training sensitivity

Each method received 14,772 panel contrasts. The ranking budget was 1,459 slots after per-donor rounding.

| Method | Calls | Unsupported | Opposite | Risk | 95% interval coverage | MAE | Failed slots | Failure at 10% budget |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Mean | 0 | 0 | 0 | — | 96.8% | 0.328 | NA | — |
| IDW | 14 | 0 | 0 | 0.0% | 97.2% | 0.261 | 517 | 35.4% |
| Plane | 5 | 0 | 0 | 0.0% | 97.2% | 0.262 | 526 | 36.1% |
| Harmonic | 37 | 3 | 0 | 8.1% | 97.0% | 0.283 | 601 | 41.2% |
| GP | 3 | 1 | 0 | 33.3% | 97.1% | 0.280 | 607 | 41.6% |
| Patch | 100 | 9 | 0 | 9.0% | 97.1% | 0.265 | 526 | 36.1% |
| Neighbors | 474 | 91 | 2 | 19.2% | 97.0% | 0.380 | 578 | 39.6% |
| Huber | 9 | 2 | 0 | 22.2% | 97.0% | 0.262 | 520 | 35.6% |
| Spline | 147 | 58 | 6 | 39.5% | 96.8% | 0.386 | 827 | 56.7% |
| BandMean | 194 | 27 | 0 | 13.9% | 96.6% | 0.371 | 608 | 41.7% |
| JointRidge | 41 | 5 | 0 | 12.2% | 97.5% | 0.265 | 521 | 35.7% |
| Trees | 1 | 0 | 0 | 0.0% | 97.7% | 0.266 | 546 | 37.4% |
| LFM | 0 | 0 | 0 | — | 96.8% | 0.390 | 1402 | 96.1% |
| Qwen | 0 | 0 | 0 | — | 96.8% | 0.324 | 919 | 63.0% |
| DeepSeek | 0 | 0 | 0 | — | 96.8% | 0.328 | 916 | 62.8% |
| Ministral | 0 | 0 | 0 | — | 97.0% | 0.295 | 633 | 43.4% |
| Gemma | 0 | 0 | 0 | — | 96.8% | 0.334 | 1041 | 71.4% |

## Expanded development, one section per donor

Each method received 2,736 panel contrasts. The ranking budget was 253 slots after per-donor rounding.

| Method | Calls | Unsupported | Opposite | Risk | 95% interval coverage | MAE | Failed slots | Failure at 10% budget |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Mean | 0 | 0 | 0 | — | 97.1% | 0.314 | NA | — |
| IDW | 0 | 0 | 0 | — | 97.5% | 0.261 | 123 | 48.6% |
| Plane | 0 | 0 | 0 | — | 97.4% | 0.261 | 118 | 46.6% |
| Harmonic | 4 | 1 | 0 | 25.0% | 97.2% | 0.287 | 132 | 52.2% |
| GP | 1 | 1 | 0 | 100.0% | 97.3% | 0.281 | 128 | 50.6% |
| Patch | 20 | 4 | 0 | 20.0% | 97.2% | 0.266 | 118 | 46.6% |
| Neighbors | 77 | 16 | 1 | 20.8% | 96.8% | 0.381 | 131 | 51.8% |
| Huber | 1 | 1 | 0 | 100.0% | 97.1% | 0.260 | 118 | 46.6% |
| Spline | 23 | 10 | 0 | 43.5% | 97.1% | 0.393 | 168 | 66.4% |
| BandMean | 23 | 3 | 0 | 13.0% | 96.8% | 0.366 | 134 | 53.0% |
| JointRidge | 6 | 1 | 0 | 16.7% | 97.5% | 0.268 | 121 | 47.8% |
| Trees | 0 | 0 | 0 | — | 97.8% | 0.263 | 121 | 47.8% |
| LFM | 0 | 0 | 0 | — | 97.1% | 0.371 | 247 | 97.6% |
| Qwen | 0 | 0 | 0 | — | 96.9% | 0.310 | 184 | 72.7% |
| DeepSeek | 0 | 0 | 0 | — | 97.2% | 0.314 | 180 | 71.1% |
| Ministral | 0 | 0 | 0 | — | 97.4% | 0.287 | 126 | 49.8% |
| Gemma | 0 | 0 | 0 | — | 97.1% | 0.320 | 195 | 77.1% |

## Original development, one section per donor

Each method received 2,736 panel contrasts. The ranking budget was 253 slots after per-donor rounding.

| Method | Calls | Unsupported | Opposite | Risk | 95% interval coverage | MAE | Failed slots | Failure at 10% budget |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Mean | 0 | 0 | 0 | — | 92.8% | 0.314 | NA | — |
| IDW | 26 | 4 | 0 | 15.4% | 91.8% | 0.261 | 121 | 47.8% |
| Plane | 19 | 4 | 0 | 21.1% | 91.4% | 0.261 | 114 | 45.1% |
| Harmonic | 35 | 10 | 1 | 28.6% | 91.8% | 0.287 | 130 | 51.4% |
| GP | 45 | 10 | 1 | 22.2% | 91.8% | 0.287 | 126 | 49.8% |
| Patch | 37 | 5 | 0 | 13.5% | 91.1% | 0.260 | 117 | 46.2% |
| Neighbors | 119 | 30 | 1 | 25.2% | 93.7% | 0.381 | 128 | 50.6% |
| Huber | 23 | 5 | 0 | 21.7% | 91.0% | 0.260 | 120 | 47.4% |
| Spline | 58 | 25 | 0 | 43.1% | 92.5% | 0.393 | 163 | 64.4% |
| BandMean | 92 | 25 | 1 | 27.2% | 92.9% | 0.366 | 134 | 53.0% |
| JointRidge | 9 | 1 | 0 | 11.1% | 89.4% | 0.276 | 132 | 52.2% |
| Trees | 0 | 0 | 0 | — | 90.2% | 0.275 | 137 | 54.2% |
| LFM | 0 | 0 | 0 | — | 92.7% | 0.371 | 243 | 96.0% |
| Qwen | 0 | 0 | 0 | — | 92.7% | 0.310 | 188 | 74.3% |
| DeepSeek | 0 | 0 | 0 | — | 92.8% | 0.314 | 175 | 69.2% |
| Ministral | 0 | 0 | 0 | — | 92.1% | 0.287 | 142 | 56.1% |
| Gemma | 0 | 0 | 0 | — | 92.4% | 0.320 | 201 | 79.4% |

