# Discovery results

[Findings](../../docs/DISCOVERY.md) · [Methods](../../docs/DISCOVERY_METHODS.md) · [Interactive screen reader](../../docs/screens.html) · [Reproduction](../../docs/REPRODUCTION.md)

## Choosing a screen

| Table | Read it for |
|---|---|
| [Panel space](screen_space.csv) | All 696 possibilities, training round scores, and 500 reweighted searches |
| [Search history](screen_trace.csv) | Every expansion, improving exchange, stopping point, and exhaustive check |
| [Round validation](screen_validation.csv) | Fit on all early rounds, exclude overlapping parents, or hold out one named early round |
| [Retest summary](screen_summary.csv) | Fixed panels, later agreement, and same-budget reference distribution |
| [Retest decisions](screen_retest.csv) | Scores within original rounds and expected maximum percentile at shortlist sizes one and three |
| [Earlier leaders](screen_leaders.csv) | Actual earlier IDs and later percentiles for all tied leaders |
| [Parent sensitivity](screen_uncertainty.csv) | Selected-panel differences from the eight-setting comparators, with and without round 2 |
| [Additional checks](screen_challenges.csv) | Remaining five settings, plus the 23 final profiles outside the 58 paired retests |

C denotes crystalline powder and F denotes amorphous film. `C50_5.5` means crystalline powder at 50 °C, pH 5.5. Each setting uses duplicate observations when both are available for scoring. The fit label `all` includes only the 191 earlier training designs. Empty reference entries indicate a comparison outside the one-to-three-setting search.

## Conditional rank simulation

| Table | Read it for |
|---|---|
| [Regularization](simulation_tuning.csv) | Earlier round held out, candidate shrinkage, and energy score |
| [Later evaluation](simulation_evaluation.csv) | Error, distribution score, coverage, and width by scope and input set |
| [Profile predictions](simulation_profiles.csv) | Observed fractional rank and the simulated mean and central 90% range for each of 464 cells |

## Biochemical and structural checks

| Table | Read it for |
|---|---|
| [Design features](design_features.csv) | Sequence descriptors, ESM-2 scores, and ICCG status |
| [Fold membership](design_folds.csv) | Parent, effective training size, and maximum identity for each held-out design |
| [Predictions](design_predictions.csv) | Log-transformed powder observations and held-out predictions |
| [Setting scores](design_conditions.csv) · [Means](design_summary.csv) | Error, R², and Kendall τ-b within settings and averaged across settings |
| [Training size](design_size_control.csv) | One hundred randomly thinned fits at each method’s matched training sizes |
| [Film features](film_features.csv) · [Breadth](film_breadth.csv) | Input chemistry, group, product-positive counts, and cross-group prediction |
| [Within-group statistics](film_patterns.csv) | Complete-case feature tests and common maximum-statistic correction |
| [Structural agreement](structure_agreement.csv) | Whole-chain and common-position comparisons with eight crystal structures |

## Archived material associations

[Linked records](archive_links.csv) give one row per sequence-bearing source record. [Chemical categories](archive_chemistry.csv), [named bins](archive_names.csv), and [environments](archive_environment.csv) give coverage. [Habitat overlap](archive_overlap.csv) checks support for a taxon-adjusted comparison. [Indicator counts](archive_associations.csv) and [blocked predictions](archive_prediction.csv) audit archive associations. Read the [material key](../../data/discovery/README.md) before interpreting the labels. Counts across categories can overlap.
