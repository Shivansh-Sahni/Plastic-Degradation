"""Optional aggregate audit of the unmodified PANDA source from Ahituv et al."""

import argparse
from hashlib import sha256
from pathlib import Path

import pandas as pd


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path, help="PRO-34-e70282-s002.xlsx")
    args = parser.parse_args()
    if (
        sha256(args.source.read_bytes()).hexdigest()
        != "490d889239cb0ddcc33aa02f80a1a964e6b811b8fd3c0df14b0eab18a7d23161"
    ):
        raise ValueError("Review archive has changed")
    raw = pd.read_excel(args.source, "PANDA")
    raw["sheet_row"] = raw.index + 2
    data = raw[raw["Reaction Temperature (C)"].between(20, 35)]
    keys = [
        "UniName",
        "Reference Paper Title",
        "Reaction Temperature (C)",
        "pH",
        "Reaction Time (h)",
        "Enzyme Concentration (uM)",
    ]
    groups = data.dropna(subset=keys).groupby(keys)
    matched = []
    for _, group in groups:
        if {"powder", "film"} <= set(group["Substrate Morphology"]):
            matched.append(group)
    match = pd.concat(matched)
    if set(match.sheet_row) != {166, 167, 168, 169}:
        raise ValueError("Investigate matches")
    print(
        f"{len(data)} of {len(raw)} records, {data.UniName.nunique()} names, {data[keys[1]].nunique()} titles, {len(matched)} matched enzyme groups"
    )
    for form, g in match.groupby("Substrate Morphology"):
        z = g.set_index("UniName")["Measured Degradation"].astype(float)
        print(f"{form}: IsPETase / RgPETase = {z['IsPETase'] / z['RgPETase']:.3f}")


if __name__ == "__main__":
    main()
