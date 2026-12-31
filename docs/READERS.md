# Offline results readers

The repository includes three independent HTML reports. Each embeds its data and works without an external server. GitHub ordinarily shows the source of an HTML file. Download the file or open it in a local checkout with JavaScript enabled.

| Report | Questions to explore | Source tables |
| --- | --- | --- |
| [Assay and retest explorer](explorer.html) | Select an earlier round, temperature, pH, and shortlist size. Compare later performance for choices made on different materials. Inspect the separate three-material study. | [Primary PET study](../results/pet/README.md) |
| [Screen selection and simulation](screens.html) | Compare 696 candidate panels and examine the uncertainty of simulated rankings against measured retests. | [Discovery analysis](../results/discovery/README.md) |
| [Ranking limits and reversals](rankings.html) | Change which conditions a ranking can use. Try five round-5 designs to see a pair switch order. Move a hypothetical intermediate to test what one measurement can establish. | [Ordering and hypothesis analysis](../results/frontier/README.md) |

## Interpretation

A retained signal of 100% means the shortlist contained a design with the highest observed signal in that group. It says nothing about the fraction of material converted. A ranking agreement of 100% can follow from fitting a separate order to every observed condition. Simulated ranks and the hypothetical slider are illustrations, never observations for the 18 proposed intermediates.

## Rebuild and verify

Run these checks at the repository root after [installation](../README.md#quickstart).

```sh
python scripts/make_explorer.py --check
python scripts/make_screen_reader.py --check
python scripts/make_rank_reader.py --check
```

For static artwork, see the [classification comparison](grouped-validation.svg) and the [PET figure catalog](FIGURES.md). The [reproduction guide](REPRODUCTION.md) explains how to render the figures in PDF, SVG, and PNG.
