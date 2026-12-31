# Figure captions and export guide

The [figure directory](figures/) contains vector PDF, editable SVG, and 300 dpi PNG for each figure. The source table links below point to numerical values. Keep the source citations with the figures.

## Figure 1. Material matching in a later assay round

![Rank transfer and selection](figures/01-retest.png)

**A.** Earlier film and crystalline powder ranks versus later crystalline powder activity for 58 TfCut2 designs. The two points nearly coincide at 70 °C, pH 6.5. **B.** Fraction of the best observed later powder result retained after advancing one to three designs. Each setting within each earlier round contributes equally. Earlier group sizes were 4, 30, and 24. The dashed line shows uniform selection without replacement. Source measurements from [Norton-Baker et al.](https://doi.org/10.1038/s41467-026-78471-3), supplementary data file 1. [A](../results/pet/design_conditions.csv) · [B](../results/pet/retest_summary.csv)

## Figure 2. Matched effects of a four-substitution design

![Paired direction changes](figures/02-design-pairs.png)

Within each of nine TfCut2 backgrounds, arrows compare the mean of two child wells with the mean of two parent wells on film and crystalline powder in that order. A dot marks an opposite-direction comparison with nonoverlapping well ranges on both materials. Short row labels are the final identifying tokens preceding ICCG. Source measurements from [Norton-Baker et al.](https://doi.org/10.1038/s41467-026-78471-3). [Full names, parent links, and wells](../results/pet/matched_design_pairs.csv)

## Figure 3. Fixed-condition rank transfer and the 30 °C buffer contrast

![Matched material grids](figures/03-forms.png)

**A.** Difference in Kendall τ-b against crystalline powder between amorphous powder and film for 18 enzymes per cell. **B.** Total aromatic products for three illustrative enzymes on crystalline powder after 96 h. Error bars are reported SDs of three reactions. NP7 and NP7.5 are phosphate buffers. H7.5 denotes HEPES. C6 is citrate, B8 bicine, and G9 glycine. Reanalysis of [Erickson et al.](https://doi.org/10.1038/s41467-022-35237-x), D6. [A](../results/pet/conditions.csv) · [B](../results/pet/panel.csv)

## Supplementary figure. Selected 30 °C time courses

![Time courses for enzymes 503 and 711](figures/04-time-courses.png)

Means and reported SDs from [Erickson et al.](https://doi.org/10.1038/s41467-022-35237-x), D7. The two panels use different buffers and y-axis scales. Raw concentrations should be compared across materials within a panel. The points are observed means. Connecting lines have no kinetic interpretation. [Data](../results/pet/time_course.csv)

These figures are new visualizations of CC BY 4.0 source data. They change the grouping, calculations, and display. Credit the original authors, identify this reanalysis, and include the [license](https://creativecommons.org/licenses/by/4.0/) with reuse.

## Figure 5. Choosing a short screen

[Figure 5](figures/05-screen-search.png) compares averaged ranks for remeasured designs from three earlier groups. In A, an open circle marks each group and a diamond marks their unweighted mean. In B, the selected three-setting score is compared with each full panel. The horizontal lines span the central 95% of differences across 2,000 parent reweightings. R3–4 excludes the smallest group. In C, the five targets omit the selected temperature and pH combinations. Bars represent mean absolute errors on a fractional rank scale. See [decisions](../results/discovery/screen_retest.csv), [differences](../results/discovery/screen_uncertainty.csv), and [simulations](../results/discovery/simulation_evaluation.csv).

## Figure 6. Relatedness and transfer

[Figure 6](figures/06-relatedness.png) compares held-out R² in two tasks. A averages eight setting-specific scores for 81 designs. The additional identity filter also changes training sample size. B pools predictions over 50 numbered constructs with matching structures across seven held-out groups. Its target is the number of film conditions reporting nonzero products. See [design scores](../results/discovery/design_summary.csv), [size controls](../results/discovery/design_size_control.csv), and [breadth](../results/discovery/film_breadth.csv).

Use `python scripts/discovery_figures.py` to render Figures 5 and 6. The [extended methods](DISCOVERY_METHODS.md) and [source register](../data/pet/README.md) apply.
