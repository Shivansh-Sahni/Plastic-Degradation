"""Geometry checks on published PETase coordinates. No ligand docking or structure generation."""

import argparse
import re
from io import StringIO
from pathlib import Path
from zipfile import ZipFile

import numpy as np
import pandas as pd
from Bio.Align import PairwiseAligner
from Bio.PDB import PDBParser, Superimposer
from Bio.PDB.SASA import ShrakeRupley
from Bio.SeqUtils import seq1
from sources import check

from plastic_degradation.pet.inputs import erickson, require, save, verify_files

XRAY = dict(
    zip(
        ["202", "306", "606", "611", "702", "703", "705", "711"],
        ["7QJ" + i for i in "MNOPQRST"],
        strict=True,
    )
)
PARSER = PDBParser(QUIET=True)
SURFACE = ShrakeRupley(probe_radius=1.4, n_points=100)


def residues(chain):
    return [r for r in chain if r.id[0] == " " and "CA" in r]


def letters(rs):
    return "".join(seq1(r.resname) for r in rs)


def protein_only(chain):
    """Compare isolated protein with protein. Waters and other ligands can mask a surface."""
    for r in list(chain):
        if r.id[0] != " " or "CA" not in r:
            chain.detach_child(r.id)
            continue
        for atom in list(r):
            if atom.element in {"H", "D"}:
                r.detach_child(atom.id)
    return chain


def shape(chain):
    chain = protein_only(chain)
    rs = residues(chain)
    s = letters(rs)
    # Whole isolated chain. Surface fractions are residue classes, not atom chemistry.
    SURFACE.compute(chain, level="R")
    area = sum(r.sasa for r in rs)
    row = {"n": len(s), "sasa_A2": area}
    for name, aa in [("aromatic", "FWY"), ("charged", "DEKR"), ("apolar", "AVILMFWY")]:
        row[name + "_share"] = sum(r.sasa for r, l in zip(rs, s, strict=True) if l in aa) / area
    motifs = [m.start() + 2 for m in re.finditer("(?=G.S.G)", s)]
    row["motifs"] = len(motifs)
    # If there are multiple motifs, report the closest Ser OG to a histidine NE2.
    pairs = [
        (float(rs[i]["OG"] - r["NE2"]), i)
        for i in motifs
        if "OG" in rs[i]
        for r in rs
        if r.resname == "HIS" and "NE2" in r
    ]
    if pairs:
        distance, i = min(pairs)
        row.update(
            motif=s[i - 2 : i + 3],
            ser_resnum=rs[i].id[1],
            near_His_A=distance,
            ser_OG_sasa_A2=rs[i]["OG"].sasa,
        )
        local = [j for j, r in enumerate(rs) if r["CA"] - rs[i]["OG"] <= 10.0]
        row["local_n"] = len(local)
        row["local_aromatic_A2"] = sum(rs[j].sasa for j in local if s[j] in "FWY")
    return row


def compare(af, xt):
    a = residues(af)
    b = residues(xt)
    aligner = PairwiseAligner(
        mode="global", match_score=2, mismatch_score=-1, open_gap_score=-8, extend_gap_score=-0.5
    )
    left, right = aligner.align(letters(a), letters(b))[0].indices
    pairs = [
        (a[i]["CA"], b[j]["CA"])
        for i, j in zip(left, right, strict=True)
        if i >= 0 and j >= 0 and a[i].resname == b[j].resname
    ]
    fits = {}
    for label, cutoff in [("all", 0), ("B_ge_70", 70)]:
        selected = [pair for pair in pairs if pair[0].bfactor >= cutoff]
        fits[label + "_aligned"] = len(selected)
        if len(selected) >= 3:
            sup = Superimposer()
            sup.set_atoms(*zip(*selected))
            fits[label + "_rmsd_A"] = sup.rms
    for j, key in enumerate(("model", "crystal")):
        # Keep the full protein as the occluding surface, then sum over identical positions.
        common = [pair[j].get_parent() for pair in pairs]
        area = sum(r.sasa for r in common)
        fits[key + "_common_sasa_A2"] = area
        for name, aa in [("aromatic", "FWY"), ("charged", "DEKR"), ("apolar", "AVILMFWY")]:
            value = sum(r.sasa for r in common if seq1(r.resname) in aa)
            fits[key + "_common_" + name + "_share"] = value / area
    return fits


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--cache", type=Path, default=Path("runs/cache"))
    ap.add_argument("--out", type=Path, default=Path("runs/features"))
    args = ap.parse_args()
    check(args.cache, "structure")
    verify_files(Path("data/pet"))
    seq, _film, panel, *_ = erickson(Path("data/pet"))
    rows = []
    experiments = []
    with ZipFile(args.cache / "af.zip") as archive:
        paths = {
            Path(p).stem: p
            for p in archive.namelist()
            if p.endswith(".pdb") and "AlphaFold_models/" in p
        }
        for key in sorted(k for k in seq if k.isdigit()):
            for model in range(5 if key in panel.enzyme.unique() else 1):
                path = paths[f"PETcan_{key}_{model}"]
                obj = PARSER.get_structure(key, StringIO(archive.read(path).decode()))
                chain = next(obj.get_chains())
                s = letters(residues(chain))
                offset = seq[key].find(s)
                info = {
                    "enzyme": key,
                    "model": model,
                    "substring_offset": offset,
                    "mean_CA_B_field": np.mean([r["CA"].bfactor for r in residues(chain)]),
                }
                info.update(shape(chain))
                rows.append(info)
                if model == 0 and key in XRAY:
                    x = PARSER.get_structure(key, args.cache / (XRAY[key] + ".pdb"))[0]["A"]
                    crystal = shape(x)
                    experiments.append(
                        dict(enzyme=key, pdb=XRAY[key], **compare(chain, x), **crystal)
                    )
            print(key, offset, flush=True)
    require(len(experiments) == 8, "X-ray reference mismatch")
    save(pd.DataFrame(rows), args.out, "structure_features")
    save(pd.DataFrame(experiments), args.out, "xray_check")


if __name__ == "__main__":
    main()
