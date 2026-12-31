"""Render the grouped validation means as an accessible, standalone SVG."""

import argparse
import csv
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / "results/baselines/grouped_cross_validation_summary.csv"
TARGET = ROOT / "docs/grouped-validation.svg"


def render():
    with SOURCE.open(newline="") as stream:
        scores = {
            (r["features"], r["grouping"]): float(r["balanced_accuracy_mean"])
            for r in csv.DictReader(stream)
        }
    elements = [
        """<svg xmlns="http://www.w3.org/2000/svg" width="960" height="362" viewBox="0 0 960 362" role="img" aria-labelledby="title desc">
<title id="title">Balanced accuracy by validation group</title>
<desc id="desc">Sequence alone retains the highest mean balanced accuracy when test families are held out.</desc>
<rect width="960" height="362" fill="#f5f8fa" rx="14"/>
<g font-family="Arial, Helvetica, sans-serif" fill="#142d40">
<text x="34" y="44" font-weight="bold" font-size="25">How well do the models transfer to unseen families?</text>
<text x="34" y="75" font-size="17" fill="#455e71">Mean balanced accuracy across three folds</text>
<circle cx="45" cy="112" r="7" fill="#1662ac"/>
<text x="62" y="118" font-size="17">Hold out identical sequences</text>
<path d="M335 103 l9 9 -9 9 -9 -9Z" fill="#ae451b"/>
<text x="353" y="118" font-size="17">Hold out taxonomic families</text>"""
    ]

    def x(value):
        return 260 + (value - 0.5) * 1210

    for tick in range(50, 101, 10):
        pos = x(tick / 100)
        elements.append(f'<path d="M{pos} 147v158" stroke="#cfdae1"/>')
        elements.append(
            f'<text x="{pos}" y="334" font-size="16" text-anchor="middle" fill="#455e71">{tick}%</text>'
        )
    for i, (key, title) in enumerate(
        [
            ("sequence", "Sequence"),
            ("taxonomy_length", "Taxonomy + length"),
            ("combined", "All features"),
        ]
    ):
        y = 169 + 56 * i
        a = scores[key, "taxonomic_family"]
        b = scores[key, "exact_sequence"]
        elements.append(f'''<text x="34" y="{y + 6}" font-size="18" font-weight="bold">{title}</text>
<path d="M{x(a):.2f} {y} H{x(b):.2f}" stroke="#8399aa" stroke-width="3"/>
<path d="M{x(a):.2f} {y - 9} l9 9 -9 9 -9 -9Z" fill="#ae451b"/>
<circle cx="{x(b):.2f}" cy="{y}" r="7" fill="#1662ac"/>
<text x="{x(a) - 16:.2f}" y="{y + 6}" text-anchor="end" font-size="17" font-weight="bold" fill="#983b15">{a:.1%}</text>
<text x="{x(b) + 16:.2f}" y="{y + 6}" font-size="17" font-weight="bold" fill="#165691">{b:.1%}</text>''')
    return "\n".join(elements + ["</g></svg>", ""])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    if parser.parse_args().check:
        if TARGET.read_text() != render():
            raise SystemExit("Regenerate the figure with python scripts/plot_results.py")
    else:
        TARGET.write_text(render())
