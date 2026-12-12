# Independent expanded-development rerun | exploratory extension, 12 December 2026, UTC+05

This is an additional fit with a different development population. It leaves v2 replay, extra-site validation of that replay, and every v1 file in place. Established after earlier v1, HAB, ITC and tumor results. No GSE313918 outcome has been scored or summarized. Do not treat the change as preregistration. Do not use any GSE313918 data to train, tune, recalibrate, choose methods or decide when to stop. Only GSE313918 is the test for this analysis. Never evaluate the expanded fit on its development sources.

**Motivation.** Separate more measured test sites from a genuinely larger training experiment. Aim for approximately 10–20 times as many development donors and roughly ten times as many training positions. Take all the complete prespecified cohorts below, with no performance filtering. Preserve original 2/1/2 core roles and all original role masks. Use distinct additional studies in different roles to keep all sections from any donor, as well as all within-study technical batches, on one side of each new boundary. Whole-study shifts in tissue, assay and pathology confound sample size. Do not call the difference a causal effect of sample size. Do not train on the previously held-out core, HumanPilot or GSE307403. Exclude a failed cohort only for source-level issues, missing genes, unresolved key conflicts or incomplete access, before the split hash. No training on high-definition samples.

| Role | Additional sources | Expected total keys including v1 development |
|---|---|---:|
| Training | ERC (27), LBD (10) | 39 |
| Tuning | LC (8), HYP (7), HAB (3) | 19 |
| Scale calibration | ITC (4), MS (7), Front (25) | 38 |
| Test | GSE313918 (45 donors, up to 246 sections) | 45 |

The principal comparison uses the same exact sealed masks as the unexpanded fit. The author-key-balanced sweep of one preselected section per donor is a separate sensitivity subset. Include all verified accepted GSE313918 samples when acquisition finishes. Show counts by area, all-donor and one-per-donor summaries separately, do not add denominators. Keep acquisition independent of outcomes. Eligibility follows ../design/PROTOCOL.md and audit/brain_eligibility.tsv in the enclosing v2 project. Use geometry.build unchanged, including all five development conditions, repeat train, tuning, calibration, negative control and scoring with unchanged code. Five language model banks and their response alphabet remain fixed, the supervised slope check and scale multipliers are refitted. All 17 methods have the same outcomes and growing and original fits are evaluated on identical held-out cases. No training of the GGUF weights.

Compare Patch with IDW at the locked threshold and per-donor 10% ranking quota, plus each method with its own earlier fit using the same donor resamples. Report threshold coverage and predictive interval coverage, the risk/call tradeoff and shortfall. Descriptive only, no winner claim. Frozen LM controls retain a zero-call guarantee. Report the 17-way comparison and the six scale checks separately.

### Pre-fit software correction, 18:02 UTC+05

Internal review identified that role strings BigSweep and BigAtlas would seed different binomial halves from Sweep and Atlas for the same measurements. Route the expanded score's split-only seed through the corresponding unexpanded role. Test identity across actual, half1, half2, empty-half indicators and cases. No GSE313918 score had been generated. Original scripts and hashes retained in audit/expand_initial.* in the enclosing project. The comparison of full measurements, model fitting, predictions and direction thresholds is unchanged.

Include a byte-identical copy of the panel dictionary in expanded/design so the same input check resolves from both working directories. Compare it by SHA-256 and include in the final fit lock. No change to features.
