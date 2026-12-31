"""Prepare only the frozen TfCut2 examples, their controls and the 5ZOA reference."""

import argparse
import json
from pathlib import Path

import pandas as pd
from Bio.PDB import PDBParser
from Bio.SeqUtils import seq1

from plastic_degradation.frontier.cohort import model_input, panel
from plastic_degradation.pet.inputs import digest, require

REFERENCE = "4d7bddca25f42e399f788563457a470b1cd40e50498ffc279c2f775519182681"
SET = "390d8efa4295eb02e4731b94293cbfccbe6a678c8a9b9646e06dac6fc41dbab3"


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("runs/cache"))
    opts = parser.parse_args()
    path = opts.cache / "5ZOA.pdb"
    require(digest(path.read_bytes()) == REFERENCE, "5ZOA coordinates changed")
    chain = PDBParser(QUIET=True).get_structure("5ZOA", path)[0]["A"]
    sequence = "".join(seq1(r.resname) for r in chain if r.id[0] == " ")
    root = Path("data/pet")
    rows = panel(root)[1]
    d = pd.read_excel(root / "norton_baker.xlsx", "designs")
    d = d[d.rnd.eq("RND5")].set_index("sample_id")
    payload = model_input(
        {
            **rows,
            "TfCut2": d.at["TfCut2_WT", "aa"],
            "TfCut2-ICCG": d.at["TfCut2_WT_ICCG", "aa"],
            "5ZOA": sequence,
        }
    )
    require(digest(payload) == SET and len(json.loads(payload)) == 39, "Frozen structures changed")
    out = Path("runs/fixed-structures.json")
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_bytes(payload)
