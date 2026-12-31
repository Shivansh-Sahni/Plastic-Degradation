"""Build a self-contained, network-free reader for individual PET selection decisions."""

import argparse
import csv
import json
from collections import defaultdict
from pathlib import Path
from statistics import mean


def load(folder, name):
    with (folder / (name + ".csv")).open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def payload(folder):
    groups = defaultdict(list)
    wells = defaultdict(list)
    meta = {}
    for r in load(folder, "design_observations"):
        ref = (r["rnd"], r["temp"], r["ph"], r["seq_hash"])
        wells[(*ref, r["material"])].append(float(r["activity"]))
        meta[ref] = r["sample_id"]
    for (rd, t, p, seq), sample in meta.items():
        if rd == "RND5":
            continue
        early = [mean(wells[rd, t, p, seq, m]) for m in "FC"]
        target = mean(wells["RND5", t, p, seq, "C"])
        groups[f"{rd}/{t}/{p}"].append([meta["RND5", t, p, seq], *early, target, False, sample])
    triads = defaultdict(dict)
    for r in load(folder, "panel"):
        if r["enzyme"] == "204":
            continue
        key = (r["temp"], r["buffer"], r["enzyme"])
        triads[key][r["material"]] = float(r["mg_L"])
        if r["material"] == "F":
            triads[key]["cap"] = r["capped"] == "True"
    for (t, p, enzyme), v in triads.items():
        groups[f"D6/{t}/{p}"].append([enzyme, v["F"], v["A"], v["C"], v["cap"], enzyme])
    metrics = {}
    for r in load(folder, "retest_choices"):
        if r["target"] == "C":
            key = "/".join(r[x] for x in ["rnd", "temp", "ph", "k"])
            metrics[key] = [float(r[c]) for c in ["switched", "matched", "random"]]
    for r in load(folder, "conditions"):
        for k in [1, 2, 3]:
            metrics[f"D6/{r['temp']}/{r['buffer']}/{k}"] = [
                float(r[f"{m}_capture{k}"]) for m in ("F", "A", "random")
            ]
    if len(groups) != 54 or len(metrics) != 162:
        raise ValueError("Unexpected screen count")
    return {"groups": groups, "scores": metrics}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--results", type=Path, default=Path("results/pet"))
    parser.add_argument("--out", type=Path, default=Path("runs/explorer.html"))
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    layout = Path(__file__).with_name("explorer.template.html").read_text()
    data = json.dumps(
        payload(args.results), sort_keys=True, separators=(",", ":"), allow_nan=False
    ).replace("<", r"\u003c")
    html = layout.replace("/*PAYLOAD*/", data)
    if args.check:
        if html != Path("docs/explorer.html").read_text():
            raise ValueError("Regenerate docs/explorer.html")
        print("Explorer matches all 162 decisions.")
        return
    args.out.parent.mkdir(exist_ok=True, parents=True)
    args.out.write_text(html, encoding="utf-8")


if __name__ == "__main__":
    main()
