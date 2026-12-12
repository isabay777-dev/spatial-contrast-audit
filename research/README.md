# Research code and verification

The benchmark asks whether a predicted difference inside a missing tissue patch is supported by measured expression. This folder contains the scoring source and two ways to check it. The commands below run from the repository root. Neither uses a network connection.

## Run six public tests

```sh
python3 -B research/test_synthetic.py
```

Only Python and NumPy are required. These tests construct small hexagonal lattices in memory. They exercise the original functions for masking, outcome isolation, right-minus-left orientation, constant surfaces, correlated uncertainty and classification of unsupported claims. They require no study files. They verify the mechanics and do not estimate performance on human tissue.

## Rebuild the measured benchmark with local inputs

```sh
python3 -B research/rebuild.py --inputs /path/to/BioAI10 --output /private/work/new-run
```

Replace both example paths. The input is the existing study root with the original and expanded study exports listed in [inputs.sha256](inputs.sha256). This file lists relative paths and digests only. The output must be a **new private directory outside the repository** whose parent exists. Keep the entire output private because it contains local input copies, per-case scores and logs. Use a fresh directory for each run. The command refuses a pre-existing output path and stops if a required input or program differs.

The private replay requires 51 frozen study files (about 211 MB of inputs). It includes the earlier benchmark's reference predictions as regression-test fixtures. The original checkpoint is rebuilt and checked against its fixture. All expanded fits and their predictions are rebuilt from the count panels. Five cached tables of logits from synthetic prompts provide fixed language-model response curves. The original weight inventory is checked for integrity only. No language-model weights, HDF5 libraries, external compiler or model service are needed. See [input requirements](INPUTS.md) for data origin and replay limits.

**Test environment.** CPython 3.12.16, NumPy 2.3.5, macOS on Apple silicon, POSIX shell. The supplied [runtime](runtime.sh) sets one math-library thread for the main scientific processes. Assertions must stay enabled. The output is checked byte for byte against one software environment. Other processors, math libraries, compression implementations or versions may change exact hashes. A failed comparison needs investigation. The presence of a checksum alone is not an independent validation of the science.

## What gets checked

- [programs.sha256](programs.sha256) covers the 28 frozen implementation files. The wrapper stages code from this folder. It never loads programs from the external study directory.
- [checks.sha256](checks.sha256) tests 17 geometry and fit manifests and two rendered summaries.
- [expected.sha256](expected.sha256) contains 241 expected numerical file hashes. The command writes `verification.tsv` at the output root and `v2/logs/rebuild.log` within it. It also generates `v2/TABLES.md` and the offline `v2/Comparison.html`.
- [Independent scorer](scripts/verify.py) recomputes the measured outcomes and decisions without importing the predictor code. [Paired analysis](scripts/compare_fits.py) verifies shared outcomes and resamples donor keys. [Language control audit](scripts/response_audit.py) reconstructs the finite-input responses from logits and visible context.

## Read the implementation

| Question | Start here |
|---|---|
| What is hidden, and what may a predictor see? | [Lattice](scripts/geometry.py), [input validation](scripts/lockdata.py), [prediction checks](scripts/score.py) |
| How are the 17 methods implemented? | [Original controls](scripts/baseline.py), [original fit](scripts/ref.py), [additional predictors](scripts/additions.py) |
| How were the training population and cap changed? | [Expanded fit](scripts/expand.py), [density sensitivity](scripts/dense.py), [site accounting](scripts/used.py) |
| How do nominal confidence and matched budgets differ? | [Metrics](scripts/metrics.py), [crossed calibration diagnostic](scripts/crossed.py) |
| How do the separate exploratory experiments work? | [Simulations](scripts/control.py), [high-resolution squares](scripts/square.py), [area strata](scripts/area.py) |

The files in `scripts/` retain the original relative paths and coding conventions for byte-identical verification. Use the wrapper from the repository root. Historical shell entry points and the optional language-model source files are present because the original design hashes cover them. The wrapper does not launch the language-model engine.
