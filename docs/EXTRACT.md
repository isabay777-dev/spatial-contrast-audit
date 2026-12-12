# Recreate the prefrontal test table

[extract_atlas.py](../extract_atlas.py) rebuilds the **GSE313918 evaluation panel** for [section.py](../section.py). The two steps below recover the measured-table audit with the supplied expanded IDW and Patch parameters. Acquiring the public archives is a separate step. The extractor works offline and checks the complete cohort. It trains no models. The other studies, training and 17-method comparisons still require the [full workflow](../research/README.md).

## Prepare local inputs

Use a private directory outside the repository, shown here as `../atlas`. Keep the archives, sample metadata and resulting individual records there. Check the original terms and cite both [GSE313918](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE313918) and its [associated study](https://pubmed.ncbi.nlm.nih.gov/42551425/), as well as the [HESRT mirror](https://huggingface.co/datasets/Biogod/HESRT/tree/46dae795746f2ac0baa3395931a05e9ec568cb30), release 2026-09-17-v1.7, resolved revision `46dae795746f2ac0baa3395931a05e9ec568cb30`. Permission to access a study does not automatically authorize redistribution.

1. Save the [GEO brief sample records](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE313918&targ=gsm&form=text&view=brief) as plain text in `../atlas/samples.soft`. The records must contain the sample characteristics and supplementary file links.
2. Save the [release catalogue](https://huggingface.co/datasets/Biogod/HESRT/resolve/46dae795746f2ac0baa3395931a05e9ec568cb30/releases/2026-09-17/catalog.csv) unchanged as `../atlas/catalog.csv`. Its required SHA-256 is `1f4a53871f52ab112e0120563ae4f3b682774ed51c8818a94b7c9aca4d150094`.
3. Select catalogue rows with `gse_id` equal to `GSE313918`. Obtain all 246 [sample archives](https://huggingface.co/datasets/Biogod/HESRT/tree/46dae795746f2ac0baa3395931a05e9ec568cb30/releases/2026-09-17/samples/GSE313918) and store them by original filename in `../atlas/hesrt`. To construct a file URL append the catalogue's `archive_path` to `https://huggingface.co/datasets/Biogod/HESRT/resolve/46dae795746f2ac0baa3395931a05e9ec568cb30/`. The compressed archives total 6,505,134,501 bytes. No other studies from the catalogue are needed. Use the exact revision and original filenames.

## Run locally from the repository root

The extractor uses Python 3.9+ with NumPy, h5py and a local `zstd` executable on PATH. The tested extraction environment was CPython 3.9.6, NumPy 2.0.2, h5py 3.14.0 and zstd 1.5.7 on macOS arm64. The extractor reads one package at a time, decompresses it in memory and buffers the full output until verification passes. Use a new destination in an existing private directory. The software declines existing files or destinations inside its own directory.

```sh
python3 -B extract_atlas.py --samples ../atlas/samples.soft --catalog ../atlas/catalog.csv --archives ../atlas/hesrt --output ../atlas/panel.tsv
```

For scoring use the [reference scoring environment](SECTION.md), CPython 3.12.16 and NumPy 2.3.5.

```sh
python3 -B -W error::RuntimeWarning section.py --input ../atlas/panel.tsv
```

## What the checks establish

The pinned catalogue binds the archive and expression member digests. GEO donor and region fields must agree with catalogue values. Source filenames are checked against member provenance. The program checks sparse matrix shape and counts, the identity of the twelve genes by symbol and Ensembl ID, barcode and grid uniqueness, tissue flags and hexagonal positions. The original total across 36,601 features forms the denominator. Among 1,034,910 filtered spots, 63 with no counts are omitted.

The result contains 1,034,847 rows across 246 sections, 64 tissue blocks and 45 source donor groups. Its SHA-256 must equal `817c2c4e1a3651908bedce8ca65e23772af5b52883a3f02c20a39df247f2b180`. Keep this table private. The deterministic donor grouping preserves linkage between sections. Hashing does not make records anonymous. Sample names are retained because they determine the mask seed. Output order is by accession and barcode. Scoring sorts coordinates within section.

Expected scoring totals are 3,693 eligible masks and 14,772 contrasts per method. IDW calls 14 with zero unsupported. Patch calls 95 with nine weak and zero opposite. These are the threshold results. For the equal-workload comparison run `python3 -B -W error::RuntimeWarning compare.py --input ../atlas/panel.tsv`. The 1,459 available decisions per method include 525 failures for Patch and 517 for IDW. This reconstruction uses the checked mirror and primary sample metadata. It does not independently compare all expression files to the original GEO matrices.
