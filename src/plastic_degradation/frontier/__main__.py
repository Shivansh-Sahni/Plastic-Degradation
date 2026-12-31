"""Rebuild the fixed PET hypotheses, independent ceilings and missing-reading analyses."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

from ..pet import inputs
from ..pet.__main__ import compare
from . import cohort, evidence, orders, paths, replication, stress, subsets, validation


def build(root, out):
    src = root / "pet"
    frozen = root / "frontier"
    cards, proteins, combined = cohort.run(src, out)
    meta, activity = inputs.engineered(src)
    _, _, panel, _, diff = inputs.erickson(src)
    inputs.require(diff.empty, "Check D3 vs D6")
    routes, grids = paths.run(src, out, proteins)
    validation.run(routes, panel, out, grids)
    stress.run(src, out, routes, grids)
    orders.run(frozen, out, meta, activity, panel)
    subsets.run(meta, activity, panel, out)
    replication.run(frozen, out, meta, activity, panel, cards, combined)
    evidence.independent_sources(frozen, out, cards)
    evidence.geometry(frozen, out, proteins)
    evidence.literature(frozen, out)
    print(f"Wrote {len(list(out.glob('*.csv')))} tables and 18 unmeasured hypotheses to {out}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true")
    mode.add_argument("--out", type=Path)
    args = p.parse_args()
    if args.check:
        ref = Path("results/frontier")
        with TemporaryDirectory() as folder:
            out = Path(folder)
            build(Path("data"), out)
            compare(out, ref)
            inputs.require(
                (out / "proposals.fasta").read_bytes() == (ref / "proposals.fasta").read_bytes(),
                "Hypothesis bytes changed",
            )
    else:
        build(Path("data"), args.out or Path("runs/frontier"))


if __name__ == "__main__":
    main()
