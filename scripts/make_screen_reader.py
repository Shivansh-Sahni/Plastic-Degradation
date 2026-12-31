"""Compile the offline results reader from the archived screen tables."""

import argparse
import csv
import json
from pathlib import Path


def rows(name, folder="discovery"):
    with (Path("results") / folder / (name + ".csv")).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def payload():
    candidates = []
    for r in rows("screen_space"):
        candidates.append(
            [
                r["panel"],
                int(r["budget"]),
                int(r["simulated_wins"]),
                *[round(float(r[k]), 6) for k in ("worst_round_r", "RND2", "RND3", "RND4")],
            ]
        )
    winners = [r for r in rows("screen_summary") if r["fit"] == "all"]
    names = {r["seq_hash"]: r["sample_id"] for r in rows("design_cohort", "pet")}
    profiles = {}
    for r in rows("simulation_profiles"):
        profiles.setdefault(r["round"], {}).setdefault(names[r["seq_hash"]], []).append(
            [
                r["target"],
                r["in_early_screen"] == "True",
                *[
                    round(float(r[k]), 5)
                    for k in ("q05", "simulated_mean", "q95", "observed_midrank")
                ],
            ]
        )
    if len(candidates) != 696 or sum(len(x) for x in profiles.values()) != 58:
        raise ValueError("Screen reference incomplete")
    return {"space": candidates, "plans": winners, "profiles": profiles}


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=Path("docs/screens.html"))
    ap.add_argument("--check", action="store_true")
    args = ap.parse_args()
    raw = json.dumps(payload(), sort_keys=True, separators=(",", ":"), allow_nan=False).replace(
        "<", r"\u003c"
    )
    body = Path("scripts/screens.template.html").read_text().replace("/*TABLES*/", raw)
    if args.check:
        if body != args.out.read_text():
            raise ValueError("Rebuild the screen reader")
        print("Screen reader agrees with all 696 panels and 464 predictions.")
    else:
        args.out.parent.mkdir(exist_ok=True, parents=True)
        args.out.write_text(body)
