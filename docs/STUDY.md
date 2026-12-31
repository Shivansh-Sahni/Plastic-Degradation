# Selecting a PET hydrolase for a different material

[Extended screen search and biochemical tests](DISCOVERY.md) · [Interactive retests](explorer.html) · [Methods](ANALYSIS.md)

**Question.** If the next measurement will use crystalline PET powder, what is lost by choosing an enzyme on amorphous film? How often does a change to an enzyme have the same apparent effect on both materials?

This exploratory reanalysis uses reported activity measurements. The decision unit is the protein design. A film assay and a powder assay can give different answers even when the enzyme, load, buffer, temperature, and duration are matched. A ranking alone cannot identify the physical mechanism.

## 1. What survives a new assay round?

[Norton-Baker et al.](https://doi.org/10.1038/s41467-026-78471-3) used evolutionary sequence design and rational substitutions to produce and test PET hydrolases. Their study selected promising designs for remeasurement. Of 82 TfCut2 designs in the last round, 81 had duplicate measurements for all 16 material–temperature–pH combinations. We found 58 with the same amino acid sequence and a complete earlier panel at the same settings. The earlier groups contained 4, 30, and 24 designs. These are remeasurements of known sequences.

**Rank agreement.** Across the eight matched settings, mean Kendall τ-b against the later powder measurement was 0.503 using earlier powder scores and 0.328 using earlier film scores. The difference was +0.175. A profile bootstrap gave a central 95% range of +0.095 to +0.260. Resampling 26 recorded parent groups gave +0.085 to +0.271. The smallest setting difference was +0.003 at 70 °C and pH 6.5. At that setting, the methods were nearly tied. For the reciprocal film target, earlier film averaged 0.636 versus 0.348 for earlier powder.

**Selection.** In each original round and setting, advance the top one, two, or three designs. Look up the best later powder signal among those advanced. Divide it by the highest later powder signal available in that same group. Average the 24 fractions equally.

| Designs advanced | Powder screen | Film screen | Uniform random | Advantage of powder |
|---:|---:|---:|---:|---:|
| 1 | 93.4% | 81.1% | 61.5% | 12.3 points |
| 2 | 96.0% | 87.6% | 75.4% | 8.4 points |
| 3 | 96.9% | 90.3% | 82.9% | 6.6 points |

For one advancement, matching the material won 13 comparisons, tied seven, and lost four. Dropping one sequence at a time kept the mean advantage between 9.7 and 18.5 points. Dropping the four-design round raised it to 20.7 points. For the reciprocal film target the single-choice advantage was 7.6 points. Repeating selection with just one earlier well and one later well reduced the powder advantage to 7.0–9.9 points across the four well combinations. Matching still helped, but its apparent size depended on measurement quality. Restricting the rank comparison to the 55 ICCG-containing designs gave mean τ-b 0.481 for powder and 0.295 for film. The result is consistent with a benefit from matching the intended assay. It gives no assurance that a particular observed winner will repeat.

[Condition table](../results/pet/design_conditions.csv) · [Choice records](../results/pet/retest_choices.csv) · [Batch sensitivity](../results/pet/retest_influence.csv)

## 2. An apparent improvement depends on the endpoint

![Direction of the measured change for nine pairs at two temperatures](figures/02-design-pairs.png)

The original authors reported average benefits from the four ICCG substitutions. We compared each available design with its own matched parent within the final round. The contrasts keep all other positions fixed within each pair. They do not isolate the four individual residue effects.

At **50 °C**, film activity increased in 35 of 36 pair–pH settings. Powder activity increased in 23. Thirteen changes favored film but disfavored powder. One showed the reverse. Six of nine backgrounds contributed a reversal. Only four of the 14 reversals survived a stricter requirement that the two child wells lie fully above or below the two parent wells on both materials. At **70 °C**, both means increased in all 36 settings. This result is compatible with a stability benefit at high temperature, but does not identify stability as the causal pathway.

For the pair abbreviated **12_1**, all four 50 °C comparisons reversed direction. At pH 6.5 the film mean rose from 69.975 to 231.755 while the powder mean fell from 205.410 to 129.055 in the reported activity units. The powder wells overlap. At pH 5.5 the decrease and the increase both had separated well ranges. Pair **14_88** increased on both materials in all eight settings and offers a useful comparator. These examples were selected after inspection.

[Exact pairs and wells](../results/pet/matched_design_pairs.csv) · [Pair summary](../results/pet/paired_summary.csv)

## 3. Can a powder of different crystallinity serve as a proxy?

[Ahituv et al., supplementary Figure 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC12432417/) already found that ranks agreed better between powders than between amorphous film and amorphous powder at enzyme-specific settings. We reconstructed that result from [Erickson et al.](https://doi.org/10.1038/s41467-022-35237-x), Table D7. With the NP7.5 series for enzyme 611, median correlations across time-point pairs were 0.821 between powders and 0.645 between amorphous forms. The minimum across all comparisons was 0.470. The source includes two settings for 611. Both choices are reported.

We then used **Table D6**, where all 18 retained enzymes faced the same 30 combinations of temperature and buffer. The target remained crystalline powder. Mean rank agreement was 0.836 with amorphous powder and 0.527 with film. The mean difference of +0.309 had a profile-resampling range of +0.171 to +0.498. All 30 cell differences were positive. Assigning values below 10 mg/L to zero left 27 positive differences and a mean of +0.227. Excluding cells with any capped film value left ten cells and a mean difference of +0.309. These overlapping conditions are correlated.

![Thirty matched settings and observed buffer-dependent changes at 30 degrees](figures/03-forms.png)

At **30 °C** the best observed film enzyme was LCC ICCG in all six buffers. The best crystalline powder enzyme was 611 in citrate and both phosphate buffers, and LCC ICCG in HEPES, bicine, and glycine. The phosphate and HEPES results at nominal pH 7.5 are particularly useful.

| Powder endpoint, mg/L at 96 h | 611 | LCC ICCG | 503 |
|---|---:|---:|---:|
| Phosphate, pH 7.5 | 433.23 ± 27.11 | 238.89 ± 3.46 | 138.14 ± 0.84 |
| HEPES, pH 7.5 | 151.05 ± 4.86 | 196.43 ± 3.72 | 104.62 ± 4.23 |

Values are reported means ± SD. A two-enzyme set of 611 and LCC ICCG covered all six **observed** powder maxima. Advancing three enzymes based on film also retained all six. The benefit of another screen depends on how many candidates can advance. Enzyme 503, which ranked among the first three on powder in all six buffers, offers a contrast to the leaders. At 30 °C in glycine, the separate D7 time course gave 383.18 mg/L on crystalline powder and 0.67 mg/L on film after 168 h. A separate warning comes from 711 in phosphate at pH 7. The film signal was 13.55 mg/L in D6 and zero at the matched 96 h D7 time point.

[Cell-level calculations](../results/pet/conditions.csv) · [Robustness](../results/pet/sensitivity.csv) · [Time course](../results/pet/time_check.csv)

## 4. What the archive and models add

The historical filter removed a whole sequence when any association carried a No flag. This exactly reconstructs the ordered label-1 records after restoring the historical missing PMBD polymer labels. Ten of 74 distinct PET-linked sequences disappeared. Two were lost through another polymer despite a Yes flag for PET. The entries for 24 Erickson proteins match their source sequences exactly. Of those, 23 had at least one positive D3 measurement. Among the other 27 tested numbered constructs, 14 did. Database inclusion therefore defines a different sample from the full tested panel.

Withholding all joint MMseqs2 components containing source constructs removed 68 sequences before refitting the historical classifier. Its score had τ-b 0.047 with the number of film settings with nonzero reported product, and −0.010 at 30 °C. A ridge model using ESM-2 embeddings had held-group R² of −0.165 for the full count. A negative R² means larger squared error than the overall mean benchmark. Frozen model preference also failed to rank the remeasured designs reliably. In the 58-design comparison, summed masked scores had τ-b −0.231 against later average powder rank. Sequence plausibility is a weak basis for advancement here.

For 16 mapped enzymes, the correlation of predicted apolar surface share with the film-minus-powder rank gap was −0.568. This descriptive association spans a small set of related scaffolds. An apparent association for the serine oxygen surface changed from −0.63 to −0.09 across structure models. Motif matches do not establish catalytic identity. No structural descriptor is validated as a design rule.

[Ledger](../results/pet/pet_ledger.csv) · [Film diagnostics](../results/pet/film_models.csv) · [Structure checks](../results/pet/structure_associations.csv)

## 5. Relevance to water

Aromatic products in buffer are evidence of hydrolysis under a particular assay. They do not quantify mineralization, ecological benefit, or particle clearance. Film and powders differ in contact area, processing history, and material properties. A nominal pH match leaves buffer identity, ionic effects, and possible pH drift unresolved.

The [marine study](https://doi.org/10.3389/fbioe.2022.930140) reported 785.9 ± 27.8 µM MHET for Ple629 and 52.9 ± 1.1 µM for Ple628 from PET nanoparticles after 72 h at 30 °C. It also reported failure of Ple629 on film. The two archival accessions map to these enzymes. A separate [marine PE-H study](https://doi.org/10.3389/fmicb.2020.00114) reported no detectable wild-type bottle-film hydrolysis despite amorphous-film activity. These are qualitative checks on transfer. Only two sequenced PET rows say Marine and 77 of 86 have no isolation environment. The archive cannot establish aquatic adaptation.

[Palacios-Mateo et al.](https://doi.org/10.1186/s43591-025-00132-x) provide a warning about endpoints. In spiked sludge at 55 °C, reported total solutes were 42.83 and 42.34 mM at the two enzyme amounts, while the MHET share fell from 11.6% to 1.1%. Temperature differed between sludge and the buffer control. Keep this [context table](../results/pet/matrix_context.csv) separate. [Huang et al.](https://doi.org/10.1007/s44307-026-00104-z) address natural seawater directly in a different system.

A defensible next measurement would compare the same enzymes on characterized fibers recovered from water, with an independent preparation and matched references. Report soluble products separately and measure residual polymer. The present data support assay selection and follow-up contrasts. They do not establish a new catalyst, a crystallinity mechanism, or field efficacy.

### A separate check in the 20–35 °C range

In the [PANDA supplement from Ahituv et al.](https://pmc.ncbi.nlm.nih.gov/articles/PMC12432417/), 46 of 244 records had reported temperatures from 20 through 35 °C. Only two enzyme–paper groups matched film and powder after requiring the same reported temperature, pH, duration, and molar enzyme concentration. Both came from [Sagong et al.](https://doi.org/10.1016/j.jhazmat.2021.126075). At 30 °C, the PANDA values gave an IsPETase to RgPETase product ratio of 7.18 on film and 1.10 on powder. **The order stayed the same while the margin changed.** The ratios use secondary transcriptions from Figure 1C–D and have no reconstructed error bars. This check describes coverage within the review file. It cannot establish coverage of all publications or performance in water.

[Check the aggregate calculation](REPRODUCTION.md#optional-review-coverage-check). The matched data motivate reporting both ranking and retained signal in the main analysis.
