# A shorter PET screen and the limits of sequence prediction

[Study](STUDY.md) · [Screen reader](screens.html) · [Methods and tests](DISCOVERY_METHODS.md) · [28 tables](../results/discovery/README.md) · [Reproduce](REPRODUCTION.md)

## Could three settings stand in for eight?

Each published TfCut2 variant was evaluated across several material, pH, and temperature combinations. If a study can afford only a few of these settings per design, which ones best preserve the average powder ranking in a later round? This question concerns performance across environments in a laboratory panel. The [primary analysis](STUDY.md) asks how much activity a shortlist retains in one matched setting. Those two questions use different scores.

We searched the [Norton-Baker et al. measurements](https://doi.org/10.1038/s41467-026-78471-3) for panels containing one, two, or three of the 16 settings. The training set comprised 191 designs with complete earlier measurements and no exact sequence in the final round. Within each earlier round, the search rewarded panels whose ranks in one well predicted the mean powder rank across all eight settings in the other well. A panel had to perform well even in its weakest training round.

The selected three-setting panel used **crystalline powder at 50 °C and pH 5.5, 70 °C and pH 4.5, and 70 °C and pH 7.5**. We then compared earlier ranks against round 5 in a separate set of 58 remeasured designs. These are selected repeats on one scaffold. All analyses were developed retrospectively.

| Earlier information | Mean correlation with later powder rank | Median across same-size panels | Mean later percentile of the chosen design |
|---|---:|---:|---:|
| One selected setting | 0.721 | 0.561 | 74.7 |
| Two selected settings | 0.823 | 0.651 | 73.1 |
| Three selected settings | **0.867** | 0.692 | **80.2** |
| All eight powder settings | 0.855 | — | 80.2 |
| All eight film settings | 0.573 | — | 67.3 |

Each entry averages three comparisons with 4, 30, and 24 designs. Percentiles describe relative position across eight powder conditions. A uniformly random selection averages the 50th percentile. The nonmonotone one- and two-setting results illustrate why optimizing a ranking can leave the very top choice worse. [Round-level decisions](../results/discovery/screen_retest.csv) · [Selected IDs](../results/discovery/screen_leaders.csv) · [Summary](../results/discovery/screen_summary.csv)

![Retest correlations, differences under parent reweighting, and errors in predicted fractional ranks](figures/05-screen-search.png)

### Where the selection could fail

- **Search stability.** The winning panel appeared in 205 of 500 reweighted training searches. Four of 560 three-setting panels had higher mean correlation on the later comparison. That comparison was never used to change the selected panel. [All candidates](../results/discovery/screen_space.csv)
- **Small rounds.** Removing the four-design group gave correlations of 0.829 for the selected panel and 0.825 for full powder. Across all groups the difference was +0.012. Reweighting the 26 shared parent blocks gave a central 95% range of −0.029 to +0.052 for this difference. There is insufficient evidence of superiority or equivalence. [Uncertainty](../results/discovery/screen_uncertainty.csv)
- **Related designs.** Removing training rows that shared an immediate parent label with any final design reduced training to 53 designs in two rounds. The new three-setting choice achieved 0.740 on the 58 retests. The change combines identity of training families, size, and batch coverage.
- **Repeated settings.** Restricting the later target to the five settings omitted by the screen gave correlations of 0.840, 0.746, and 0.832. The other 23 complete final designs lacked comparable earlier panels. For them, reversing replicate direction gave correlations of 0.965 and 0.893 on those five settings within round 5. This last comparison cannot measure time or batch transfer. [Challenges](../results/discovery/screen_challenges.csv)

## What did the generative model add?

A conditional model generated 512 possible later rank profiles for each of the 58 selected designs. It learned the joint variation of ranks across settings and replicates in earlier rounds. We evaluated the generated distributions against real remeasurements. The simulation outputs stay separate from the experimental values. [Explore every profile](screens.html) · [Scoring table](../results/discovery/simulation_evaluation.csv)

| Earlier inputs | Mean absolute error on five other settings | Coverage of nominal 90% range | Mean width |
|---|---:|---:|---:|
| Three selected powder settings | 0.171 | 84.2% | 0.574 |
| Three film settings at the same temperatures and pH | 0.214 | 88.8% | 0.715 |
| Full powder | 0.162 | 82.3% | 0.513 |
| Full film | 0.212 | 87.6% | 0.701 |
| Unconditional reference | 0.250 | 92.6% | 0.895 |

The five targets exclude the three temperature–pH pairs used in the selected screen. The eight-setting comparators retain all eight earlier inputs. Fractional rank ranges from 0 to 1. Narrower ranges from powder generally missed the nominal coverage target, so these are provisional distributions. A satisfactory average rank correlation can coexist with substantial errors for specific conditions. Norton-Baker and colleagues generated and assayed the proteins. This project generates screening panels and simulated assay profiles. It claims no new protein sequence.

## How far do biochemical features travel?

![Conditional prediction scores by split, plus cross-group performance for film breadth](figures/06-relatedness.png)

**Designed proteins.** Across 81 complete designs, adding sequence chemistry, mutation count, ICCG status, and frozen ESM-2 scores to the film measurement gave a mean held-out R² of 0.581 for log-transformed powder activity when immediate parents were held together. Film alone scored 0.274. Excluding training designs with at least 90% direct sequence identity to any test design reduced the combined result to −0.260. The median training set shrank from 77 to 15, with only three designs in the smallest fold. Randomly thinning the parent-only training sets to the same sizes yielded median R² 0.043 with a broad range across 100 draws. Both sample size and relatedness matter for interpreting the comparison. [Prediction scores](../results/discovery/design_summary.csv) · [Size control](../results/discovery/design_size_control.csv)

**Natural diversity.** For 50 numbered constructs with matching structural models in [Erickson et al.](https://doi.org/10.1038/s41467-022-35237-x), the best of the six tested models by pooled R² used global surface properties. Its R² was only 0.014 for the number of film settings with reported product above zero. In 48 complete cases no measured feature survived a family-wise permutation check across 19 descriptors within the seven published groups. The smallest adjusted value was 0.267 for glycine fraction. [Feature tests](../results/discovery/film_patterns.csv) · [Grouped predictions](../results/discovery/film_breadth.csv)

**Coordinates.** Across eight crystal/model pairs, the median absolute difference in whole-chain solvent-accessible area was 446 Å². Enzyme 202 has 379 modeled and 301 resolved positions in these representations. Summing only identical aligned residues reduced the maximum discrepancy across pairs from 7,478 to 488 Å². Surface area agreement depends on coordinate coverage. It cannot demonstrate access to a solid polymer chain. [Coordinate comparison](../results/discovery/structure_agreement.csv)

## What can the historical archive tell us?

The recovered [PlasticDB records](https://doi.org/10.1093/database/baac008) include 413 sequence-bearing links, 208 different strings, and 35 material labels. There are 107 links to aromatic-containing polyesters and 232 to aliphatic polyesters under the working classification. Different experiments measured different outcomes. Hydrolysis of a polyester ester bond does not establish cleavage of a polyethylene backbone. Polymer composition, additives, processing, surface area, and exposure remain separate variables. See the [review of enzymatic recycling evidence](https://pmc.ncbi.nlm.nih.gov/articles/PMC11955835/) and [PET reporting guidance](https://doi.org/10.1038/s41467-025-60016-9).

- A GxSxG sequence pattern appeared in 58 of 65 unambiguous aromatic-ester records and 48 of 66 aliphatic-ester records after deduplication. Restricting the archive to records marked “No” for extrapolation left only six aromatic examples. The pattern is common in both groups. [Counts and sensitivity](../results/discovery/archive_associations.csv)
- Within the 43 sequences suitable for a matched comparison, generic enzyme names scored 0.294 versus 0.275 for taxon tokens and 0.270 for the training proportion alone on block-averaged Brier error. Lower is better. These results do not resolve biochemical convergence. [Report-blocked estimates](../results/discovery/archive_prediction.csv)
- Isolation environment was missing on 261 rows. After removing contradictory assignments, only one taxon token had both aquatic and terrestrial records in the restricted comparison, with one sequence on each side. There is no basis here for an adjusted habitat effect. Sewage and sludge are separate categories of evidence from open water. [Coverage](../results/discovery/archive_environment.csv) · [Overlap](../results/discovery/archive_overlap.csv)

## Where to take the paper

Lead with the matched selection question and use the three-setting analysis as a secondary test. Treat the shared-parent and near-identity results as limits on generalization. The strongest next check would freeze the selected panel and compare it with full powder and film in an independent library. A separate study on characterized recovered fibers would address the water question. Neither the buffered screens nor the historical isolation labels establish field performance. The separate [protein-function benchmark](../results/function/README.md) belongs in the methods supplement if discussed.

[Prior work on PET rank transfer](https://doi.org/10.1002/pro.70282), [language-model discovery](https://doi.org/10.1038/s41467-025-61599-z), and [supervised hydrolase prediction](https://doi.org/10.1021/acscatal.5c03460) limits claims of novelty. The contribution evaluated here is the combination of a specified screening budget, a search on separate earlier designs, repeated measurements, and explicit failure tests.
