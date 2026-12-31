"""Restrained consistency check of fixed TfCut2 contrasts on the 5ZOA backbone.

These are comparative models, not independent predictions of native structure.
"""

import argparse
import csv
import hashlib
import json
import os
import random
import time
from pathlib import Path

os.environ["OPENMM_CPU_THREADS"] = "2"

import numpy as np
import openmm as mm
from Bio.SeqUtils import seq3
from openmm import app, unit
from pdbfixer import PDBFixer
from scipy.spatial import cKDTree

TEMPLATE = "4d7bddca25f42e399f788563457a470b1cd40e50498ffc279c2f775519182681"
FROZEN = "390d8efa4295eb02e4731b94293cbfccbe6a678c8a9b9646e06dac6fc41dbab3"
CPU = mm.Platform.getPlatformByName("CPU")
CPU.setPropertyDefaultValue("Threads", "2")


def check(path, expected):
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError("Use the exact 5ZOA input and frozen PET contrasts")


def atom_map(top):
    return {(a.residue.index + 1, a.name): a for a in top.atoms()}


def measure(modeller, reference, start, identity):
    top = modeller.topology
    nums = atom_map(top)
    xyz = modeller.positions.value_in_unit(unit.angstrom)
    xyz = np.array(xyz)
    ca = [nums[i, "CA"].index for i in range(1, 262)]

    def d(i, a, j, b):
        return np.linalg.norm(xyz[nums[i, a].index] - xyz[nums[j, b].index])

    def rms(delta):
        return np.sqrt(np.square(delta).sum(axis=-1).mean())

    heavy = [a for a in top.atoms() if a.element != app.element.hydrogen]
    contacts = cKDTree(xyz[[a.index for a in heavy]]).query_pairs(1.8)
    clashes = sum(abs(heavy[i].residue.index - heavy[j].residue.index) > 1 for i, j in contacts)
    ca_shift = xyz[ca] - reference
    pair = d(204, "SG", 253, "SG") if (204, "SG") in nums else None
    result = {
        "ca_rms_shift_A": rms(ca_shift),
        "max_ca_shift_A": np.linalg.norm(ca_shift, axis=1).max(),
        "catalytic_ca_rms_shift_A": rms(ca_shift[[129, 175, 207]]),
        "Ser_His_A": d(130, "OG", 208, "NE2"),
        "His_Asp_A": min(d(208, "ND1", 176, i) for i in ("OD1", "OD2")),
        "native_sulfur_A": d(241, "SG", 259, "SG"),
        "introduced_sulfur_A": pair,
        "nonadjacent_heavy_pairs_lt_1p8_A": clashes,
    }
    return {
        **identity,
        **{k: round(float(v), 5) if v is not None else None for k, v in result.items()},
    }


def restrained(topology, positions, ref, ff):
    system = ff.createSystem(
        topology,
        nonbondedMethod=app.CutoffNonPeriodic,
        nonbondedCutoff=1.2 * unit.nanometer,
        constraints=app.HBonds,
        removeCMMotion=False,
    )
    restraint = mm.CustomExternalForce("0.5*1000*((x-x0)^2+(y-y0)^2+(z-z0)^2)")
    for name in ("x0", "y0", "z0"):
        restraint.addPerParticleParameter(name)
    for a in topology.atoms():
        if a.name == "CA":
            restraint.addParticle(a.index, ref[a.residue.index] / 10)
    system.addForce(restraint)
    integrator = mm.VerletIntegrator(0.001)
    context = mm.Context(system, integrator, CPU)
    context.setPositions(positions)
    initial = (
        context.getState(getEnergy=True).getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    )
    mm.LocalEnergyMinimizer.minimize(context, 10, 350)
    state = context.getState(getEnergy=True, getPositions=True, getForces=True)
    final = state.getPotentialEnergy().value_in_unit(unit.kilojoule_per_mole)
    xyz = state.getPositions()
    if not (np.isfinite([initial, final]).all() and final <= initial):
        raise ValueError("Numerical problem in template relaxation")
    return xyz


def evaluate(name, seq, source, mode, dest, forcefield):
    seed = 20261231
    random.seed(seed)
    np.random.seed(seed)
    fix = PDBFixer(filename=str(source), platform=CPU)
    fix.removeHeterogens(False)
    atoms = atom_map(fix.topology)
    ref = np.array(
        [fix.positions[atoms[i, "CA"].index].value_in_unit(unit.angstrom) for i in range(1, 262)]
    )
    if len(list(fix.topology.residues())) != 261 or len(seq) != 261:
        raise ValueError("Unexpected TfCut2 length")
    changes = [
        f"{res.name}-{i}-{seq3(aa).upper()}"
        for i, (res, aa) in enumerate(zip(fix.topology.residues(), seq, strict=True), 1)
        if res.name != seq3(aa).upper()
    ]
    if changes:
        fix.applyMutations(changes, "A")
    fix.findMissingResidues()
    fix.missingResidues = {}
    fix.findMissingAtoms()
    fix.addMissingAtoms(seed=seed)
    names = [r.name for r in fix.topology.residues()]
    if names != [seq3(aa).upper() for aa in seq]:
        raise ValueError("Coordinate residue mismatch")
    model = app.Modeller(fix.topology, fix.positions)
    # Explicit topology hypotheses. Strip guessed sulfur bonds before assigning either.
    guessed = [bond for bond in model.topology.bonds() if all(a.name == "SG" for a in bond)]
    if guessed:
        model.delete(guessed)
    indices = atom_map(model.topology)
    introduced = seq[203] == seq[252] == "C"
    if mode == "paired":
        model.topology.addBond(indices[241, "SG"], indices[259, "SG"])
        if introduced:
            model.topology.addBond(indices[204, "SG"], indices[253, "SG"])
    states = [None] * 261
    states[207] = "HID"
    model.addHydrogens(pH=7.0, variants=states, platform=CPU)
    ss = sum(all(a.name == "SG" for a in link) for link in model.topology.bonds())
    if ss != (int(mode == "paired") * (1 + int(introduced))):
        raise ValueError("Unexpected sulfur topology")
    start = model.positions
    model.positions = restrained(model.topology, start, ref, forcefield)
    with dest.open("w") as f:
        app.PDBFile.writeFile(model.topology, model.positions, f)
    return measure(
        model,
        ref,
        start,
        {
            "id": name,
            "topology": mode,
            "modeled_bridges": ss,
            "sequence_sha256": hashlib.sha256(seq.encode()).hexdigest(),
        },
    )


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=Path, default=Path("runs/cache"))
    p.add_argument("--out", type=Path, default=Path("runs/geometry"))
    opts = p.parse_args()
    sfile = opts.cache / "5ZOA.pdb"
    fixed = Path("runs/fixed-structures.json")
    check(sfile, TEMPLATE)
    check(fixed, FROZEN)
    seqs = json.loads(fixed.read_text())
    opts.out.mkdir(parents=True, exist_ok=True)
    ff = app.ForceField("amber14-all.xml", "implicit/obc2.xml")
    rows = []
    for name, seq in seqs.items():
        for mode in ("free", "paired"):
            stamp = time.monotonic()
            key = name + "_" + mode
            path = opts.out / (key + ".json")
            pdb = opts.out / (key + ".pdb")
            if not path.is_file():
                res = evaluate(name, seq, sfile, mode, pdb, ff)
                path.write_text(json.dumps(res, allow_nan=False))
                print(key, round(time.monotonic() - stamp, 2), flush=True)
            rows.append(json.loads(path.read_text()))
    with (opts.out / "geometry.csv").open("w", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=rows[0], lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
