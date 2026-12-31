"""Recreate the PET study from frozen data, without network access."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from . import (
    comparators,
    context,
    contrasts,
    designs,
    diagnostics,
    inputs,
    provenance,
    ranking,
)


def build(src, out):
    inputs.verify_files(src)
    seq, film, panel, times, diff = inputs.erickson(src)
    inputs.require(diff.empty, "Reconcile D3 versus D6 before proceeding")
    for name, table in [("film", film), ("panel", panel), ("time_course", times)]:
        inputs.save(table, out, name)
    provenance.run(src, out, seq, film, panel)
    provenance.matrices(src, out)
    comparators.run(src, out, times)
    ranking.run(panel, times, out)
    diagnostics.run(src, out, seq, film, panel)
    meta, a = inputs.engineered(src)
    designs.run(src, out, meta, a)
    contrasts.run(src, out, meta, a)
    context.run(out, panel, a, meta)
    print(f"Wrote {len(list(out.glob('*.csv')))} tables to {out}")


def compare(out, ref):
    names = sorted(p.name for p in ref.glob("*.csv"))
    inputs.require(
        len(names) > 0 and names == sorted(p.name for p in out.glob("*.csv")),
        "Result inventory differs",
    )
    for n in names:
        actual = pd.read_csv(out / n, keep_default_na=False)
        saved = pd.read_csv(ref / n, keep_default_na=False)
        try:
            pd.testing.assert_frame_equal(actual, saved, check_dtype=False, rtol=1e-6, atol=1e-7)
        except AssertionError as e:
            raise AssertionError(f"Reference mismatch in {n}") from e
    print(f"All {len(names)} reference tables agree.")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--out", type=Path)
    mode.add_argument("--check", action="store_true")
    args = ap.parse_args()
    src = Path("data/pet")
    if args.check:
        with TemporaryDirectory() as tmp:
            build(src, Path(tmp))
            compare(Path(tmp), Path("results/pet"))
    else:
        build(src, args.out or Path("runs/pet"))


if __name__ == "__main__":
    main()
