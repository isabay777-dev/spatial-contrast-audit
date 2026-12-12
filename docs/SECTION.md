# Test a measured section

[section.py](../section.py) temporarily hides measured patches and compares two fixed predictors with the withheld counts. It runs locally using Python and NumPy. See the [tested versions](../research/requirements.txt). Start in the repository root.

```sh
python3 -B section.py --example
python3 -B section.py --template > example.tsv
python3 -B section.py --input example.tsv
```

The first and last commands return identical JSON. The artificial disk has 217 spots. Both methods call three of four panels. One call agrees with the measurement, one has a weak measurement, and one points in the opposite direction. Both abstain on the flat panel. These outcomes are constructed for testing.

## Bring a table

Pass a local file with `--input`. Keep study files outside the repository. Use UTF-8 text, one spot per row, with this exact tab-separated header.

```text
section	donor	barcode	row	col	total	MBP	PLP1	MOBP	SNAP25	SYT1	SYP	GFAP	AQP4	SLC1A3	GAD1	GAD2	SLC6A1
```

- Use stable pseudonymous keys. Keep each section in one contiguous block with a single donor key and unique barcodes. A donor may have several sections. Section names seed the mask draws, so renaming a section can change its masks. Row order within each block is immaterial.
- Supply unique hexagonal array indices with constant parity of row plus column. Adjacent spots differ by (0, ±2) or (±1, ±1). Pixel coordinates and square grids are incompatible. The parser limits the padded array to 25 million cells.
- Use integer counts. `total` is the positive library size across all genes at that spot, at most 10¹². The 12 nonnegative gene counts must sum to at most this total. The four triplets encode myelin, synaptic, astroglial and GABA-related signals. A missing assay cannot be replaced with a zero count.

## Read the output

The [interior sampler](../research/scripts/lockdata.py) selects up to 18 masks per section. Each hides 61 spots, excludes 30 guard spots and observes at least 93 spots in rings 6–8. A section without eligible masks contributes no predictions. The program stops with an error when no section qualifies.

For each panel, the signal at one spot is `log2(1 + 10000 × triplet_count / total)`. The contrast is the mean on the right minus the mean on the left of the center, excluding the center column. [Prediction and scoring](../research/scripts/baseline.py) use the [expanded fit](../demo/interior.json), which contains aggregate coefficients and calibration values only. The shared routine also requires the GP range. Only inverse distance weighting (IDW) and Patch are reported. The methods receive the same visible context. Hidden counts enter the measurement after prediction.

- `eligible` counts four contrasts per mask. `mae` averages absolute error across all eligible contrasts.
- `calls` counts directional predictions reaching nominal confidence 0.95 for a margin of 0.5. `call_rate` divides calls by eligible contrasts.
- `unsupported` counts calls whose measured contrast fails the margin in the claimed direction. It combines `weak` (absolute contrast below 0.5) and `opposite` (at least 0.5 in the reverse direction). `risk` divides unsupported calls by calls and is null when there are no calls.

**Regression check.** The original local Atlas table gave 246 scored sections, 45 donor keys, 3,693 masks and 14,772 contrasts per method. All eight method metrics agreed exactly with the expanded benchmark on the tested runtime.

| Method | Calls | Unsupported | Weak | Opposite | MAE |
|---|---:|---:|---:|---:|---:|
| IDW | 14 | 0 | 0 | 0 | 0.261041 |
| Patch | 95 | 9 | 9 | 0 | 0.265007 |

Calls are sparse and differ in frequency. Zero failures in 14 calls does not establish zero risk. Output pools contrasts and reports unique supplied donor keys. It cannot establish biological independence, detect overlap with training donors or guarantee calibration on new material. These contrasts do not establish anatomical boundaries. For donor resampling, matched budgets, refitting and the complete comparison, see the [research workflow](../research/README.md).

## Runtime check

The reference replay used CPython 3.12.16 with NumPy 2.3.5 and one math-library thread. A secondary run on the same Mac with Python 3.9.6 and NumPy 2.0.2 emitted matrix-multiplication warnings. All counts agreed across 246 sections and the largest change in mean absolute error was below 10⁻¹⁵. The cause of the warnings was not established. Use the reference runtime for numerical work. The standard-library illustration in `check.py` is independent of NumPy.
