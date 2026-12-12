# Model and measurement notes

This benchmark concerns missing measured expression contrasts under artificial spatial masks. All observations are retrospective. It has no histological boundary labels, biological replicates of a natural gap or clinical endpoint.

## Outcome and calibration

Four panels of three genes are listed in [the panel dictionary](../evidence/panel.tsv). Sum their molecular counts within each panel at a spot, divide by the total retained molecular count, scale by 10,000 and take log₂(1 + scaled value). A panel contrast is the difference between right and left means inside a hidden disk. The direction uses array columns without anatomical registration. Center-column observations are hidden but have zero contrast weight. The standard analysis requires a complete 61-spot target, 30 excluded guard spots and visible rings 6–8. Each section has at most 18 seeded primary holes. Within a section and condition no target or guard appears in another hole's context. Removing the entire guarded disk before visible normalization protects the predictors. The scoring run overwrites every target and guard with a different count vector and checks exact equality of prepared inputs and predictions.

A signed claim requires a nonzero predictive mean and Φ((|mean| − 0.5)/SD) ≥ 0.95. Each panel-specific SD uses the dispersion of visible expression, the method's raw uncertainty if available, and an RMS multiplier estimated on separate calibration keys. A measurement that falls short of the 0.5 log₂-unit margin in the selected direction leaves the claim unsupported. This includes a weak contrast and a strong contrast in the opposite direction. Risk among calls is undefined when a method abstains throughout. Report opportunity cost through the call rate, detection fraction and errors per eligible contrast. Two-sided predictive coverage has a different denominator and a different interpretation from directional precision.

The 10% ranking check reserves floor(0.10 × eligible panel contrasts) slots **per donor**, orders nonzero predictions by directional confidence, breaks ties in fixed input order and charges an unfilled slot as a failure. It measures performance at a fixed decision budget, independent of whether any claim exceeds 95%. The actual fraction can be below 10% due to floors. Also report 5%, 20%, ordering by absolute predicted magnitude, margins 0.25 and 1, and complementary half-count stress. Donor bootstrap intervals use paired resamples of whole donor keys and omit resamples where a denominator vanishes. This does not capture uncertain cross-bank identity or uncertainty about the fitted models. The 17 comparisons are descriptive. The smallest observed error has no automatic superiority interpretation.

## Seventeen predictors

| Method | Function and fitting |
|---|---|
| Visible mean | Flat-rule control. Zero contrast by definition. |
| IDW | Inverse distance weighting, power chosen on the tuning split. |
| Plane | Affine least squares fitted on the context of each hole. |
| Harmonic | Discrete graph extension through the unobserved disk and guard. |
| GP | Joint Gaussian predictor with exponential covariance and a tuned range. |
| Patch | Conditional Gaussian field with learned ridge means and empirical residual covariance. The original generative comparator. |
| Neighbors | Mean of the nearest six measured sites, including distance ties. |
| Huber | Local robust affine regression with six reweighting rounds. |
| Spline | Thin-plate interpolator with affine tail and diagonal penalty 4. |
| BandMean | Average of three quantized horizontal-band differences. Same information as the five language controls. |
| JointRidge | Standardized joint-panel ridge regression on visible differences, levels, dispersion and mask radius. |
| Trees | 48 randomized multivariate regression trees, minimum six examples per child, maximum depth seven. |
| Qwen | Alibaba Qwen3.5 4B. |
| DeepSeek | DeepSeek R1 Distill Qwen 7B. This shares a model lineage with Qwen. |
| Ministral | Ministral 3 8B Instruct 2512 from Mistral. |
| Gemma | Gemma 4 12B IT. |
| LFM | Liquid AI LFM2.5 1.2B Instruct. |

The first six reproduce the original model list. The next six are additions for this task. Three methods learn prediction functions across training patches (Patch, JointRidge, Trees). IDW and GP choose their smoothing parameters on tuning donors. Others use fixed rules or local fits. All 17 have separate calibration. Only the first nine generate spot-level means. Never assign a fictitious spot reconstruction error to a direct-contrast predictor. Parameter variants are not counted as models.

## Interpretation of the five language controls

Each of the five existing local Q4_K_M checkpoints was evaluated on all 125 possible triples in a fixed, finite vocabulary. A common English prompt gives three signed, clipped differences in horizontal bands. The local C++ scorer restricts the next token to A through E, with ordinal values −2 through 2. The two mirrored raw expectations define an antisymmetric estimate. Reading an already scored combination is mathematically equivalent to repeating a deterministic prompt. The 625 inferences are synthetic response evaluations. The study values enter only through local encoding and lookup. Nothing in the GGUFs was fine-tuned or sent a patient record.

All five restricted predictions are smaller than the 0.5 decision margin in this encoding. A zero high-confidence call count is a structural consequence, which prevents a threshold precision comparison. Use identical-input BandMean and ranking at a fixed budget to compare them. The separate slope sensitivity learns one scalar per compressed method on training labels and recalibrates SD on calibration labels. Slopes can be negative. This supervised variant does not establish general-purpose reasoning accuracy. Prompt wording, choice tokens, rounding and loss of spatial information limit generalization. See [the fixed LM specification](LLM.md), [response audit](../evidence/control_responses.tsv) and [model hashes](weights_verified.tsv).

## Scope of each fit

The original re-fit uses the unchanged v1 train, tune and calibration groups. The old held-out tests serve as exact replay. Additional regions are external to this original fit. The exploratory enlarged rerun uses those designated additional sources only in the roles fixed by [expanded/PROTOCOL.md](EXPANDED.md). Its sole test is the previously unseen prefrontal series GSE313918. Fresh test labels were opened only after both fits were sealed. Changing the training, validation and calibration compositions simultaneously changes regional mix, disease, depth and assay coverage. Even a paired change in risk cannot isolate the effect of sample size. [The crossed calibration diagnostic](../evidence/Atlas_crossed.tsv) uses no additional evaluation labels for fitting.

[Code and testing](../research/README.md) · [Sources and limitations](../research/INPUTS.md) · [Original-fit protocol](PROTOCOL.md)

## Actual use of training sites

The capped expanded fit uses the original 18-interior-hole limit per training section and 2,213 training holes. A separate exploratory [density sensitivity](DENSITY.md) removes that cap on training sections only. The added centers use the same geometry and separation rule. Original holes, all tuning and calibration cases, and every test case remain unchanged. The density variant used 2,821 training holes. In each section an address is counted once even if it appears in several mask conditions. A hidden midline site is counted in training usage because the spot-level conditional model uses the full hidden target field. It is excluded from the left-right contrast. The density variant was motivated by an exposure audit after the first sweep. It is not a prespecified independent replication.
