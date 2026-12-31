# Guide to PET hypothesis and ranking results

[Main result](../../docs/FRONTIER.md) · [Methods](../../docs/RANK_METHODS.md) · [Frozen inputs](../../data/frontier/README.md) · [Evidence comparison](../../docs/PRIOR_ART.md)

The output set separates measured observations, mathematical constructions, unmeasured proposals and conditional calculations. Every CSV can be regenerated with `plastic-frontier`. Verification also checks the [FASTA](proposals.fasta) byte for byte.

| Question | Tables | Reading guide |
|---|---|---|
| Which states already exist? | [corners](corners.csv) · [reference matches](reference_matches.csv) | P and J are source measurements. CC and IG are unmeasured. Each sequence hash links to the feature records. |
| Does a fixed order suffice? | [ceilings](rank_ceiling.csv) · [cell results](rank_cells.csv) | `votes` counts comparable pairs. `achievable` is the verified maximum. `cycle_cost` is the additional loss from imposing a coherent ranking. |
| How many proteins can be ordered perfectly? | [Consistent subsets](consistent_subsets.csv) | Every pair must have evidence and no contrary vote. One maximizing order is shown, together with the number of maximizing sets. Widths describe layers for the complete point measurements only. |
| Which factors resolve conflicts? | [attribution](context_factors.csv) · [matched shuffles](shuffled_context.csv) · [opposite well](replicate_transfer.csv) | The factor shares use the optimum computed on all outcomes. The opposite-well test uses a rank average computed without the test well. |
| Are the proxies useful? | [agreement with assays](proxy_agreement.csv) · [agreement between checkpoints](model_concordance.csv) | Only measured outcomes count in the activity check. `with` and `without` refer to the published joint-block indicator. |
| Does another archive cover these proteins? | [Coverage](external_coverage.csv) · [composition contrast](composition_contrast.csv) | The archive misses known controls. The separate product-share comparison uses percentages of released monomers, independently checked against Table S3. |
| How sensitive are poses? | [geometry](geometry_summary.csv) · [paired minus free](topology_sensitivity.csv) | Distances and exposure are diagnostics of conditional models. Blanks mean an atom pair is absent or a metric is inapplicable. |
| Which changes reverse? | [gaps](endpoint_gaps.csv) · [all additions](additional_pairs.csv) · [other scaffolds](other_screens.csv) | Use bounds as a gap only for separated endpoints. A missing well makes the setting incomplete. The three-setting check is a same-round replicate comparison. |
| What remains unidentified? | [masks](observability.csv) · [additive examples](witnesses.csv) | Mask order is CC and IG on film, then CC and IG on crystalline powder. A bit indicates a known material summary. The witnesses are mathematical alternatives. |
| Can a measurement be omitted? | [paths](observed_routes.csv) · [counts](route_summary.csv) · [different conditions](condition_routes.csv) | The hidden corner was actually measured in these challenges. The grouping differs from the proposal panel. `direct_edge` requires a particular robust step. |
| How many reads? | [separate paths](read_cost.csv) · [omissions](read_omissions.csv) · [margins](margin_sensitivity.csv) | Restrict to opposed endpoints. `relative_gap` is a count of early certificates. Empty rates indicate no eligible paths. |
| What if measurements are reused? | [shared reads](shared_reads.csv) · [gap intersections](common_gaps.csv) · [intermediate details](common_gap_details.csv) | The first table unions individual choices. The second uses one joint choice per new intermediate. The oracle is a retrospective lower bound. |
| Which works were covered? | [per search](literature_scope.csv) · [overlap](literature_overlap.csv) · [comparator coverage](comparison_coverage.csv) | Identifiers can refer to the same underlying study. A blank index field means the curated DOI was not retrieved there. |

F denotes amorphous film, C crystalline powder and A amorphous powder. `TfCut2` denotes the final cohort in the ordering tables. `RND2` to `RND4` exclude all final-round sequences. `medium` means design-study pH or the D6 buffer and pH together. The [assay definitions](../../docs/ANALYSIS.md) give readout units. No comparisons are made between absolute activity values across papers.
