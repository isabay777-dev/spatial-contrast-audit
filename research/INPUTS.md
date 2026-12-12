# What a full replay needs

**Data boundary.** The human-tissue analysis begins at frozen count panels, masks and study manifests. This repository does not distribute participant-level records, raw matrices, case-level forecasts, local model outputs or weights. Public data accessions identify the underlying studies. Downloading those studies alone cannot reconstruct the precise private export. The full replay is intended for an authorized holder of the frozen study files. The synthetic tests work without them. The separate [prefrontal extraction](../docs/EXTRACT.md) reconstructs the reserved cohort for the primary fixed-model comparison without these 51 inputs.

## Input groups

| Relative location in the study export | Purpose |
|---|---|
| `derived/core.tsv`, `data/external/` | Original measured panels |
| `design/`, `v2/design/` | Outcome definition, donor roles, reference masks, prompt vocabulary, local model inventory and integrity checks |
| `results/` | Original checkpoint and three historical score tables for exact regression tests |
| `v2/data/atlas/`, `v2/data/brain/`, `v2/derived/` | Standard count panels, donor-balanced subset and coarse technical stress panel |
| `v2/data/cellx/` | Compressed square-bin counts and coverage for the high-resolution stress test |
| `v2/audit/`, `v2/models/` | Study key mapping, provenance and frozen logits for the 125 synthetic input triples per checkpoint |
| `v2/expanded/`, `v2/density/` | Locked development and density protocols and the relevant program hashes |

The exact 51 filenames and SHA-256 checksums are in [inputs.sha256](inputs.sha256). No copies of the external study's programs are required. The full replay reads input tables as local files and verifies them before staging. Keep the original names, file bytes and ordering. SHA-256 checks detect modifications and accidental substitutions. They cannot establish authorization to reuse data.

## Standard panels

Each record has tab-separated fields `section donor barcode row col total` followed by twelve counts in the order below. Each section has one donor key and unique barcodes and coordinates. Library totals must be positive and panel counts nonnegative. All four scores use log₂(1 + 10,000 × panel sum / library total). The primary direction follows increasing array column.

| Panel | Genes |
|---|---|
| Myelin | MBP, PLP1, MOBP |
| Synaptic | SNAP25, SYT1, SYP |
| Astroglial | GFAP, AQP4, SLC1A3 |
| GABA-related | GAD1, GAD2, SLC6A1 |

## Source records

- The original benchmarks use [spatialDLPFC](https://research.libd.org/spatialDLPFC/), [HumanPilot](https://research.libd.org/spatialLIBD/) and [GSE307403](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE307403).
- The enlarged fit adds entorhinal and temporal cortex [GSE307990](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE307990) and [GSE293896](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE293896) for training. It tunes on [GSE307866](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE307866), [GSE280316](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE280316) and the [Habenula Atlas](https://research.libd.org/Hb_multiome/). Scale calibration additionally uses [inferior temporal cortex](https://research.libd.org/Visium_SPG_AD/), [GSE277435](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE277435) and [GSE263034](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE263034).
- All three fits share [GSE313918](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE313918), the reserved 45-key cohort. The one-section-per-donor view is a subset. Keep every section associated with a donor together. The analyses cannot establish complete independence across anonymized study banks.
- Additional checks use [GSE226663](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE226663) and a single [10x Genomics human brain cancer specimen](https://www.10xgenomics.com/datasets/visium-hd-cytassist-6p5mm-human-brain-cancer) at two resolutions.
- Some processed count archives came from [HESRT release 2026-09-17-v1.7](https://huggingface.co/datasets/Biogod/HESRT/tree/2026-09-17-v1.7). Cite and check the terms of the underlying studies and the specific release. Access to a mirror does not grant permission to redistribute study files.

The local replay does not download these sources, re-extract HDF5, regenerate language-model logits or grant permissions for reuse. An open, end-to-end source ingestion workflow would require additional work on study-specific author mappings, provenance, raw acquisition and licensing.
