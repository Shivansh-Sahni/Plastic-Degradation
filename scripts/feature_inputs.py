"""Prepare only published PET constructs for a separate, optional model environment."""

import argparse
import json
from pathlib import Path

import pandas as pd

from plastic_degradation.pet.inputs import engineered, erickson, verify_files


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("runs/features.json"))
    args = parser.parse_args()
    src = Path("data/pet")
    verify_files(src)
    seq, film, _, _, _ = erickson(src)
    meta, _ = engineered(src)
    selected = meta[meta.complete].sample_id
    designs = pd.read_excel(src / "norton_baker.xlsx", "designs")
    designs = designs[(designs.rnd == "RND5") & designs.sample_id.isin([*selected, "TfCut2_WT"])]
    data = {
        "parent": designs.loc[designs.sample_id.eq("TfCut2_WT"), "aa"].item(),
        "designs": dict(zip(designs.sample_id, designs.aa, strict=True)),
        "film": {k: v for k, v in seq.items() if k.isdigit() and k in film.enzyme.unique()},
    }
    args.out.parent.mkdir(exist_ok=True, parents=True)
    args.out.write_text(json.dumps(data, sort_keys=True))


if __name__ == "__main__":
    main()
