"""Independent coordinate readback and experimental references for the frozen PET panel."""

import argparse
import io
import json
from pathlib import Path

import numpy as np
import pandas as pd
from Bio.PDB import PDBParser, ShrakeRupley
from Bio.SeqUtils import seq1

from plastic_degradation.pet.inputs import digest, require, save

FROZEN = "390d8efa4295eb02e4731b94293cbfccbe6a678c8a9b9646e06dac6fc41dbab3"


def chains(path):
    # Split the 77 deposited models of 4CG3 to keep the memory footprint small.
    lines = []
    for line in path.read_text().splitlines(keepends=True):
        if line.startswith("ATOM  ") and line[21] == "A" and line[76:78].strip() != "H":
            lines.append(line)
        if lines and line.startswith("ENDMDL"):
            yield PDBParser(QUIET=True).get_structure(path.stem, io.StringIO("".join(lines)))[0][
                "A"
            ]
            lines = []
    if lines:
        yield PDBParser(QUIET=True).get_structure(path.stem, io.StringIO("".join(lines)))[0]["A"]


def metrics(chain):
    def d(i, a, j, b):
        return float(chain[i][a] - chain[j][b])

    return {
        "Ser_His_A": d(130, "OG", 208, "NE2"),
        "His_Asp_A": min(d(208, "ND1", 176, k) for k in ["OD1", "OD2"]),
        "native_sulfur_A": d(241, "SG", 259, "SG"),
        "CB204_CB253_A": d(204, "CB", 253, "CB"),
    }


def references(cache, seq):
    rows = []
    paths = Path("data/frontier/coordinate_sources.txt").read_text().splitlines()
    for line in paths:
        h, name, _ = line.split()
        file = cache / name
        require(digest(file.read_bytes()) == h, "Coordinate file changed")
        for i, c in enumerate(chains(file), 1):
            sites = [k for k in range(1, 262) if k in c]
            changes = sum(seq1(c[k].resname) != seq[k - 1] for k in sites)
            require(changes == (2 if name.startswith("5ZOA") else 0), "Reference numbering")
            rows.append(
                dict(
                    pdb=file.stem,
                    model=i,
                    observed_1_to_261=len(sites),
                    differences_vs_TfCut2=changes,
                    **metrics(c),
                )
            )
    require(len(rows) == 80, "Check deposited model counts")
    return pd.DataFrame(rows)


def readback(folder, seqs):
    result = []
    exposure = ShrakeRupley(probe_radius=1.4, n_points=256)
    for key, s in seqs.items():
        for state in ("free", "paired"):
            stem = folder / (key + "_" + state)
            path = stem.with_suffix(".pdb")
            entry = json.loads(stem.with_suffix(".json").read_bytes())
            (c,) = list(chains(path))
            observed = "".join(seq1(c[i].resname) for i in range(1, 262))
            require(
                s == observed
                and len(c) == 261
                and digest(s) == entry["sequence_sha256"]
                and entry["id"] == key
                and entry["topology"] == state,
                "Chain identity",
            )
            measures = metrics(c)
            if s[203] == s[252] == "C":
                measures["introduced_sulfur_A"] = float(c[204]["SG"] - c[253]["SG"])
            else:
                require(entry["introduced_sulfur_A"] is None, "Nonexistent sulfur pair")
            errors = [abs(num - entry[k]) for k, num in measures.items() if k in entry]
            require(max(errors) < 0.002, "Unexpected distance on PDB readback")
            exposure.compute(c, level="R")
            result.append(
                dict(
                    **entry,
                    CB204_CB253_A=measures["CB204_CB253_A"],
                    max_readback_error_A=max(errors),
                    Ser130_OG_SASA_A2=c[130]["OG"].sasa,
                    four_residue_SASA_A2=sum(c[k].sasa for k in (92, 204, 209, 253)),
                    heavy_atoms=sum(1 for _ in c.get_atoms()),
                    coordinate_sha256=digest(path.read_bytes()),
                )
            )
    d = pd.DataFrame(result)
    require(len(d) == 78 and np.isfinite(d.Ser130_OG_SASA_A2).all(), "Readback incomplete")
    return d


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=Path("runs/cache"))
    p.add_argument("--poses", type=Path, default=Path("runs/geometry"))
    p.add_argument("--out", type=Path, default=Path("runs/frontier-features"))
    p.add_argument("--references-only", action="store_true")
    opts = p.parse_args()
    body = Path("runs/fixed-structures.json").read_bytes()
    require(digest(body) == FROZEN, "Regenerate the fixed PET inputs")
    seqs = json.loads(body)
    save(references(opts.cache, seqs["TfCut2"]), opts.out, "reference_geometry")
    if not opts.references_only:
        save(readback(opts.poses, seqs), opts.out, "geometry")


if __name__ == "__main__":
    main()
