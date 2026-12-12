# Data, provenance and credits

Software version 2.0.0 · 12 December 2026

## What is included

| Material | Scope |
|---|---|
| Python and shell source, optional C++ scorer source | Research programs and verification wrappers. The main benchmark starts from checked tables. The small example is self-contained. |
| Aggregate evidence, fitted coefficients, figures and model digests | Summaries and aggregate parameters for inspection. No participant-level tables or trained language-model weights are packaged. |
| Artificial counts and prompts | Generated examples and 125 combinations of three small integers. No human data were sent to the language models. |
| Study and model records | The [input catalogue](../research/INPUTS.md), [prompt set](prompts.txt) and [model digests](weights_verified.tsv) identify required inputs. Some historical filenames are specific to the original local workspace. |

## Credit the source studies

The main evaluation uses [GSE313918](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE313918) and its [associated publication](https://pubmed.ncbi.nlm.nih.gov/42551425/). Sections from different prefrontal regions can belong to one person. Nineteen keys contributed both regions. The model-development and auxiliary studies, including the [LIBD spatial resources](https://research.libd.org/spatialDLPFC/), are linked by role in the [source catalogue](../research/INPUTS.md). Some checks used the [HESRT mirror](https://huggingface.co/datasets/Biogod/HESRT/tree/2026-09-17-v1.7). The original study and mirror can describe the same measurement. Check each source's terms and cite the relevant investigators, study record and release before reuse.

Within the available records, the study excluded duplicate and overlapping known keys and used section fingerprints to check for identical observations. Distinct keys across banks are imperfect evidence of independence. Several development sources use study case or sample keys. Cohort, region, assay, depth and pathology vary together. The comparison cannot isolate an effect of training size. The high-resolution example represents a single specimen under two aggregations.

## Scope of reuse

Copyright © 2026 Issabay Yesmagambetov. The original source code is distributed under the [MIT licence](../LICENSE). Original documentation, explanatory text and figures are available under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/). Credit the author and the version of this project, link to the licence and indicate changes. These terms apply to the respective original contributions only. No licence to human data, model weights, external software or third-party material is granted here. Check applicable terms and research oversight before using study data. This software has no clinical indication. The software release is separate from any scientific article.

AI assistance was used for data handling, code, analysis, verification and presentation. The five scored language-model controls are a separate experiment. They were evaluated locally using a limited prompt alphabet. These computational checks do not constitute external peer review.

## Source attribution by study

See the [accession catalogue](../research/INPUTS.md) for the role of each source. The HESRT release 2026-09-17-v1.7 corresponds to [revision 46dae795746f2ac0baa3395931a05e9ec568cb30](https://huggingface.co/datasets/Biogod/HESRT/tree/46dae795746f2ac0baa3395931a05e9ec568cb30). It is an accession mirror. Cite the underlying studies as well as this revision.

| Data source | Primary record or publication |
|---|---|
| GSE313918 dataset | [Jackson et al. (2025)](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE313918) |
| GSE313918 article | [Petrescu et al. (2026)](https://doi.org/10.1016/j.cell.2026.07.008) |
| spatialDLPFC | [Huuki-Myers et al. (2024)](https://doi.org/10.1126/science.adh1938) |
| HumanPilot | [Maynard et al. (2021)](https://doi.org/10.1038/s41593-020-00787-0) |
| spatialLIBD | [Pardo et al. (2022)](https://doi.org/10.1186/s12864-022-08601-w) |
| GSE307990 | [Huuki-Myers et al. (2025) (preprint)](https://doi.org/10.1101/2025.11.20.689483) |
| GSE293896 | [Jin et al. (2026)](https://doi.org/10.1007/s00401-026-02981-z) |
| Habenula atlas | [Montgomery et al. (2026) (preprint)](https://doi.org/10.64898/2026.09.30.755667) |
| GSE280316 | [Mulvey et al. (2026)](https://doi.org/10.1016/j.celrep.2025.116877) |
| GSE307866 | [Mulvey et al. (2026)](https://doi.org/10.1007/s00401-026-03073-8) |
| Inferior temporal cortex | [Kwon et al. (2023)](https://doi.org/10.1089/genbio.2023.0019) |
| GSE277435 | [Fagiani et al. (2025)](https://doi.org/10.1038/s41467-025-63371-9) |
| GSE263034 | [van Olst et al. (2025)](https://doi.org/10.1038/s41591-025-03574-1) |
| GSE226663 | [Omidsalar et al. (2024)](https://doi.org/10.1038/s42003-024-05877-4) |
| GSE307403 | [Kwon et al. (2026) (preprint)](https://doi.org/10.64898/2026.02.16.706214) |

The ancillary technology test used a [Visium HD human brain cancer specimen, 6.5 mm, Space Ranger 4.1.0](https://www.10xgenomics.com/datasets/visium-hd-cytassist-6p5mm-human-brain-cancer) from 10x Genomics, licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). It was aggregated to 8 µm squares and 100 µm pitch hexagons. Both describe one specimen. No images or count matrices are redistributed.

External software dependencies retain their respective terms. See the [reference versions](../research/requirements.txt) and the [optional extraction requirements](EXTRACT.md). No external compiler, binary or language-model weights are bundled.
