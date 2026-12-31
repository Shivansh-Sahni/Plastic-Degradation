"""Build an offline, accessible explanation of the two PET inference questions."""

import argparse
import csv
import json
from pathlib import Path


def rows(name):
    with (Path("results/frontier") / (name + ".csv")).open() as f:
        return list(csv.DictReader(f))


def shortlist():
    from plastic_degradation.frontier.orders import design_wells
    from plastic_degradation.frontier.subsets import levels
    from plastic_degradation.pet.inputs import engineered, require

    meta, activity = engineered(Path("data/pet"))
    name, ids, grid, raw = next(design_wells(meta, activity))
    require(name == "TfCut2", "Round 5 panel changed")
    labels = meta.set_index("seq_hash").sample_id
    panel = [
        {"label": str(labels.at[k]), "level": int(depth), "readings": x.tolist()}
        for k, depth, x in zip(ids, levels(raw.sum(2)), raw, strict=True)
    ]
    ref = next(r for r in rows("consistent_subsets") if r["panel"] == name and r["view"] == "mean")
    seed = [ids.index(k) for k in ref["order_high_to_low"].split("|")]
    require(len(seed) == 4 and len({panel[k]["level"] for k in seed}) == 4, "Invalid chain")
    return {
        "items": panel,
        "seed": seed + [next(i for i in range(len(ids)) if i not in seed)],
        "settings": [
            f"{int(temp)} °C · pH {float(ph):g} · " + ("film" if m == "F" else "powder")
            for temp, ph, m in grid
        ],
    }


def build():
    data = {
        "shortlist": shortlist(),
        "rank": rows("rank_ceiling"),
        "factors": rows("context_factors"),
        "examples": [
            r for r in rows("endpoint_gaps") if r["view"] == "mean" and r["opposed"] == "True"
        ],
    }
    view = Path("scripts/rank_reader.html").read_text()
    return view.replace(
        "__STUDY_DATA__",
        json.dumps(data, sort_keys=True, separators=(",", ":")).replace("<", "\\u003c"),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--check", action="store_true")
    p.add_argument("--out", type=Path, default=Path("docs/rankings.html"))
    opt = p.parse_args()
    html = build()
    if opt.check:
        if html != opt.out.read_text():
            raise SystemExit("Rebuild the rank reader from the public results")
        print("Ranking and reversal reader matches its source tables.")
    else:
        opt.out.write_text(html)
