# What can a PET enzyme ranking promise?

**Paper evidence brief · December 31, 2026**

[Interactive examples](rankings.html) · [Inference and proofs](RANK_METHODS.md) · [Closest precedents](PRIOR_ART.md) · [Generated hypotheses](../results/frontier/corners.csv) · [All results](../results/frontier/README.md) · [Reproduction](../data/frontier/README.md)

## What the evidence supports

One score per enzyme loses information about *where* it works. We can count the minimum number of disagreements for any single ranking of the measured proteins, even if we let it see every result first. We can also identify precisely what additional evidence would settle a disputed change between film and powder. The two questions meet in the 18 proposed intermediates. They were chosen to expose missing comparisons, and none has a measured outcome in this study.

### Even the best common ranking misses nearly one comparison in four

Take the 81 fully measured round-5 designs from [Norton-Baker et al.](https://doi.org/10.1038/s41467-026-78471-3). At each of 16 settings, give one vote to the higher of two duplicate means. There are 51,581 strict comparisons after removing ties. The best possible common ranking satisfies **38,963**. Any single ordering, including one based on a condition-independent model score, must miss at least **12,618**. Of these, 12,448 come from direct disagreement between settings. A further 170 are unavoidable because one order must be transitive across all proteins.

Restricting the data to disjoint duplicate ranges leaves 37,717 comparisons. At least 6,856 still disagree with any common order. The second [Erickson et al.](https://doi.org/10.1038/s41467-022-35237-x) panel gives a different scale and the same qualitative limit. One order misses at least 1,905 of 12,524 decidable comparisons. We treated capped values as lower bounds and excluded one dose exception. Both source studies used some of the same PET products, so this is a transfer check across panels with shared material choices.

![Two agreement ceilings, context attribution and held-out replicate agreement](figures/07-rank-ceilings.png)

The [696 optimization records](../results/frontier/rank_cells.csv) have independently checkable integer upper bounds and matching orders. Each record is a panel, uncertainty convention and group of settings. An ordering may have multiple optima. The full-context 100% result follows from allowing a separate order for every observed setting. It measures flexibility. It cannot be interpreted as prospective accuracy.

### Can a smaller shortlist avoid the problem?

**Every group of five of the 81 designs contains a pair that changes order across the 16 settings**, using published duplicate means. Of 3,240 distinct protein pairs, 2,732 change direction and 508 have a consistent direction. None is tied everywhere. Only 57 groups of four admit one perfect order. No larger group does. This counts distinct pairs and subsets, whereas the 12,618 figure counts pair comparisons within settings.

There is a short independent proof. Assign each protein a level one above the highest level of a protein it equals or exceeds everywhere and beats somewhere. Start at level one for proteins that dominate none. The four levels contain 13, 27, 32 and 9 proteins. Proteins on the same level cannot dominate each other. Any five include at least two on the same level. The [table](../results/frontier/consistent_subsets.csv) supplies an example attaining four, and the [methods](RANK_METHODS.md) explain the cross-check.

This result depends on what counts as a comparison. Restricting votes to separated duplicate ranges reduces the number of conflicting pairs to 2,313. Two pairs give no votes. Requiring at least one vote for every included pair and no contradictions, the largest group then has **eight** proteins. In D6 the largest such group has three under both conventions. These are retrospective limits across a specified grid. Small changes between near-ties can count as reversals, and neither result precludes strong performance in a particular setting.

### When does the dominant factor change?

We revealed temperature, PET form and medium in each of six possible orders. A factor receives the mean number of comparisons recovered when it becomes available. In the table, shares use the disagreements left by one order as their denominator. The earlier cohorts exclude every round-5 sequence, and the three earlier rounds are mutually sequence-disjoint. They still share ancestry and assay methods.

| Measured cohort | Proteins | One order | Temperature share | PET form share | pH or buffer share |
|---|---:|---:|---:|---:|---:|
| Round 2 | 28 | 92.0% | 9.3% | 18.5% | **72.3%** |
| Round 3 | 74 | 78.6% | **51.0%** | 22.8% | 26.2% |
| Round 4 | 89 | 71.3% | **46.9%** | 28.2% | 24.9% |
| Round 5 | 81 | 75.5% | **49.1%** | 28.6% | 22.3% |
| Erickson D6 | 18 | 84.8% | **49.6%** | 34.1% | 16.3% |

**Round 2 is a counterexample to a universal temperature rule.** Only 3,108 of 6,048 possible pair comparisons are strict. Many outcomes tie. Four fully specified settings in one replicate have no votes. A high ceiling on a small selected subset can coexist with little information elsewhere. The leading factor in each cohort is unchanged in its interval sensitivity analysis. The partitions differ in size, the measurements are correlated, and these shares do not identify biochemical causes. [All allocations](../results/frontier/context_factors.csv)

Two further checks separate a useful classification of settings from the extra flexibility of fitting more rankings.

- **Matched relabeling.** In rounds 3, 4 and 5, the actual temperature partition and the actual material partition each outperform even the relaxed upper bounds of the other 127 matched ways to divide the measurements in two. This also holds with duplicate envelopes. Round 2 fails both checks. For the means, 102 of 128 temperature partitions and 64 of 128 material partitions have a relaxed upper bound at least as high as the observed optimum. These are comparisons of alternatives, without an experimental randomization assumption. [All shuffles](../results/frontier/shuffled_context.csv)
- **Withholding a replicate.** Aggregate the within-setting ranks of one well and ask which protein wins in the other. Reverse the wells and average the two rates. In round 5, one overall score gives 73.5%, separate scores by material give 74.9%, temperature gives 78.4%, and full context gives 82.0%. In round 2, temperature alone reduces agreement from 90.6% to 89.9%. This check reuses proteins. The [58 later retests](STUDY.md) address a different question. [Replicate results](../results/frontier/replicate_transfer.csv)

### What the sequence generator actually generated

We paired a previously measured starting sequence P with its measured joint variant J on each of nine TfCut2 backgrounds. The two intermediate arms retain one or the other of two observed changes as a block. CC refers to the two cysteine positions. IG refers to the other two positions. The generator fills **all 18 missing states** of this fixed comparison, with no score threshold or adaptive selection. The two endpoints of each square already exist. These are block recombinations on published backgrounds. No de novo folding claim follows.

[Sequence file](../results/frontier/proposals.fasta) · [36 records with hashes and status](../results/frontier/corners.csv) · [Seven reference searches](../results/frontier/reference_matches.csv)

Every proposed sequence is two substitutions from a published sequence. No complete or embedded identical string was found in seven specified reference collections, including the 886 source designs and a 13,147-record UniProt keyword snapshot. The collections overlap. Sequence distance does not establish new function, patent status or absence from other libraries. Prior studies already used the individual changes and combinations. PF05 starts with a different residue at site 204. PF03 carries an additional cysteine. Neither observation establishes a liability or mechanism.

**A useful negative control for novelty.** [HyDB 1.9](https://doi.org/10.5281/zenodo.22114476) has 40,929 observation rows. None of the 18 proposals matched its 6,390 distinct sequence fingerprints, but neither did **any of the 18 known measured endpoints**. This release predates the November source article. The absence of a hit cannot establish a new sequence. [Registry coverage](../results/frontier/external_coverage.csv)

**Two language models failed as stand-alone activity screens.** Using a higher whole-chain masked log probability as a fixed preference, the 8M and 35M ESM-2 checkpoints agreed with 42.3% and 40.7% of the strict measured round-5 comparisons. The group indicator for the joint block alone gives 62.5% when tied predictions earn half credit. The two models agree moderately on proposal order (Spearman 0.744). Shared agreement between models can accompany poor agreement with assays. We did not reverse the score after seeing the results or select a winner. [Proxy audit](../results/frontier/proxy_agreement.csv) · [Concordance](../results/frontier/model_concordance.csv)

**The structure check is deliberately conditional.** We inspected 39 fixed chains under two sulfur-bond conventions, read the coordinate files back independently, and compared local distances with four deposited structures. A restrained shared backbone favors similar geometries by construction. The paired calculation imposes covalent topology. It provides no evidence that a bridge forms. There was no independent folding, ligand-binding, expression, thermal stability or activity test. [Geometry evidence](STRUCTURE_CHECKS.md)

## How to read a sign reversal

At 50 °C, 14 of 36 paired changes have opposite mean signs on film and crystalline powder. Only four retain both signs across the duplicate ranges. At 70 °C the mean count is zero of 36. Looking beyond these nine pairs, an audit of all 16 initial additions in the workbook finds 119 complete settings out of 128. Of the 47 additional complete settings, ten show opposite mean signs and one survives duplicate separation. The extra pairs cover different starting scaffolds and changes. [All matched settings](../results/frontier/additional_pairs.csv)

![Two possible placements of unmeasured intermediate states and the impact of reusing material readings](figures/08-missing-intermediates.png)

[Ding et al.](https://doi.org/10.1016/j.bej.2024.109420) already observed a change that helped on powder and hurt on film in another enzyme background. The question here is whether a reversal can be localized to an intermediate step.

PF02 illustrates why assigning the reversal to a specific block would be premature. Place both unobserved intermediates at the midpoint between P and J. Every step reverses between materials. Instead place one at the lower value on each axis and the other at the higher value. No step reverses. The two constructions preserve the exact endpoints **and** zero additive interaction. The examples are algebraic witnesses, with no fitted intermediate activities. [All 28 witnesses](../results/frontier/witnesses.csv)

If one intermediate is strictly between the endpoints on either material, one of its two adjoining steps must reverse. The second material can remain hidden. This guarantees existence only. We tested the rule on fully observed squares made by changing the background and the joint block, distinct from the unmeasured CC and IG intermediates. At 50 °C there are 448 overlapping paths. Among 160 with opposing endpoint means, 122 contain a reversing step. Choosing the larger relative gap using only the endpoints certifies 92 with one read, versus 74 for film first and 57 for powder first. The duplicate-range test leaves 25 early certificates in 68 eligible paths. At 70 °C there are zero in 12.

**Most apparent savings vanish when measurements are shared.** Those 160 questions involve just 51 distinct intermediate settings. Forty already occur among their endpoints. For the remaining 11, asking both materials requires 22 readings. A rule using the common gap needs 21. Even a retrospective choice of which material to inspect first cannot reduce that number under the specified information model. In the separate D6 film versus crystalline powder challenge the common-gap rule needs 173 of 176 readings. Powder first needs only 168. Each D6 path changes conditions on one enzyme, so it tests the logic in a different setting. These counts describe a hypothetical masking exercise. Actual assay time, monetary savings and a prospective reduction in measurements were never measured.

[Decision rules](RANK_METHODS.md) · [Per-path comparison](../results/frontier/read_cost.csv) · [Distinct measurements](../results/frontier/common_gaps.csv) · [Sensitivity to practical margins](../results/frontier/margin_sensitivity.csv)

## A check on what the assay actually measures

Only five of 43 source identifiers with a direct film or powder record in the [HyDB material audit](../data/frontier/hydb_materials.csv) have both labels under this filter. A label pair does not make two measurements comparable. In [Groseclose et al., Table S3](https://doi.org/10.1021/acscatal.4c04321.s001), we independently checked 12 TPA percentages. LCC-LANL has a larger TPA share than LCC-ICCG at both time points on all three forms, by 2.3 to 8.7 percentage points. The reported spread intervals separate in five of six contrasts. This is **composition of released aromatic monomers**. It is possible to release very little product and still have a large TPA fraction. These comparisons stay outside the hydrolysis ranking. [Derived contrasts](../results/frontier/composition_contrast.csv)

## What belongs in the paper

Lead with the exact loss from one common ranking and its contrast across rounds. Connect that bound to the [retrospective choice of a screen](STUDY.md). Use the paired example to show what a computation can establish when only endpoints are observed. Place the generated sequences and modeling checks in a hypothesis supplement. The new scientific question is how much information a shared ranking discards and which missing observations can resolve a particular disagreement. Global priority, performance superiority, measured activity of the proposals and effectiveness in natural water remain open.
