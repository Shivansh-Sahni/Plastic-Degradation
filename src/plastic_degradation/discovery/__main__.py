"""Reproduce the secondary chemistry and screen-selection analyses without downloads."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

from ..pet import inputs
from ..pet.__main__ import compare
from . import archive, biochemistry, screens


def build(root, out):
    src = root / "pet"
    inputs.verify_files(src)
    seq, film, _, _, diff = inputs.erickson(src)
    inputs.require(diff.empty, "Reconcile assay panels")
    meta, assays = inputs.engineered(src)
    archive.run(root, out)
    biochemistry.film_breadth(src, seq, film, out)
    biochemistry.designs(src, meta, assays, out)
    screens.run(meta, assays, out)
    print(f"Wrote {len(list(out.glob('*.csv')))} discovery tables to {out}")


def main():
    p = argparse.ArgumentParser(description=__doc__)
    mode = p.add_mutually_exclusive_group()
    mode.add_argument("--out", type=Path)
    mode.add_argument("--check", action="store_true")
    args = p.parse_args()
    if args.check:
        with TemporaryDirectory() as tmp:
            build(Path("data"), Path(tmp))
            compare(Path(tmp), Path("results/discovery"))
    else:
        build(Path("data"), args.out or Path("runs/discovery"))


if __name__ == "__main__":
    main()
