"""Verify frozen bytes and key manuscript numbers. Run from the repository root."""

import argparse
import hashlib
import re
from pathlib import Path
from urllib.parse import unquote

import numpy as np
import pandas as pd
from research_tables import verify as verify_research_tables

MANIFEST = Path("checksums.sha256")


def tracked():
    for root in ("data", "results", "docs/figures"):
        for f in Path(root).rglob("*"):
            if f.is_file() and not f.name.startswith(".") and f.suffix != ".md":
                yield f
    yield Path("docs/grouped-validation.svg")


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def verify_bytes(update):
    expected = "".join(f"{sha(f)}  {f.as_posix()}\n" for f in sorted(tracked()))
    if update:
        MANIFEST.write_text(expected)
    if expected != MANIFEST.read_text():
        raise ValueError(
            "Snapshot changed. Inspect input and output differences before rebuilding checksums."
        )
    print(f"{len(expected.splitlines())} file digests verified")


def verify_links():
    count = 0
    for root in [
        "README.md",
        "CONTRIBUTING.md",
        "docs",
        "governance",
        "results",
        "data",
        "archive",
    ]:
        for p in [Path(root)] if root.endswith(".md") else Path(root).rglob("*.md"):
            for target in re.findall(r"\]\(([^)\n]+)\)", p.read_text()):
                if target.startswith(("https://", "http://", "#")):
                    continue
                path = p.parent / unquote(target.split("#")[0])
                if not path.exists():
                    raise ValueError(f"Broken reference in {p}: {target}")
                count += 1
    print(f"{count} local links verified")


def verify_claims():
    def table(name):
        return pd.read_csv(Path("results/pet") / (name + ".csv"))

    x = table("retest_summary").query("scope=='all' and target=='C' and k==1").iloc[0]
    np.testing.assert_allclose(
        [x.matched, x.switched, x.random], [0.93387839, 0.81081167, 0.61532711], atol=1e-7
    )
    y = table("design_conditions")
    np.testing.assert_allclose(
        [y.prior_C_to_C.mean(), y.prior_F_to_C.mean()], [0.503005, 0.328214], atol=1e-6
    )
    np.testing.assert_equal(table("paired_summary").opposite.to_numpy(), [14, 0])
    z = table("conditions")
    np.testing.assert_allclose(
        [z.tau_AC.mean(), z.tau_FC.mean(), z.delta.min()],
        [0.83619939, 0.52672191, 0.12795266],
        atol=1e-7,
    )
    path = Path("results/discovery")
    panels = pd.read_csv(path / "screen_summary.csv")
    chosen = panels.query("fit=='all' and budget==3").iloc[0]
    assert chosen.panel == "C50_5.5|C70_4.5|C70_7.5"
    np.testing.assert_allclose(
        [chosen.mean_r, chosen.median_panel_mean_r], [0.86686636, 0.69225631], atol=1e-7
    )
    sim = pd.read_csv(path / "simulation_evaluation.csv").query(
        "scope=='five_other' and model=='selected'"
    )
    np.testing.assert_allclose(
        [sim.mae.mean(), sim.coverage_90.mean()], [0.171, 0.842], atol=0.0005
    )
    models = (
        pd.read_csv(path / "design_summary.csv")
        .query("model=='film_sequence'")
        .sort_values("split")
    )
    np.testing.assert_allclose(models.r2, [0.5807455124, -0.2596853163], atol=1e-7)
    tests = pd.read_csv(path / "film_patterns.csv")
    np.testing.assert_allclose(tests.family_p.min(), 0.2665)
    path = Path("results/frontier")
    ceiling = (
        pd.read_csv(path / "rank_ceiling.csv")
        .query('context=="none" and view=="mean"')
        .set_index("panel")
    )
    assert tuple(ceiling.loc["TfCut2", ["votes", "achievable", "unavoidable", "cycle_cost"]]) == (
        51581,
        38963,
        12618,
        170,
    )
    assert tuple(ceiling.loc["Erickson", ["votes", "achievable", "unavoidable"]]) == (
        12524,
        10619,
        1905,
    )
    stable = (
        pd.read_csv(path / "consistent_subsets.csv")
        .query('panel=="TfCut2" and view=="mean"')
        .iloc[0]
    )
    assert (stable.max_proteins, stable.conflicting_pairs, stable.silent_pairs) == (4, 2732, 0)
    cards = pd.read_csv(path / "corners.csv")
    assert cards.evidence.eq("unmeasured_proposal").sum() == 18
    reads = (
        pd.read_csv(path / "read_cost.csv").query('source=="designed_50" and view=="mean"').iloc[0]
    )
    assert (reads.opposed_endpoints, reads.relative_gap, reads.full) == (160, 92, 122)
    origins = pd.read_csv("data/frontier/comparators.csv")
    bib = Path("docs/references.bib").read_text().lower()
    assert len(origins) == 48 and all(d.lower() in bib for d in origins.doi)
    print("Headline values verified")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--refresh-manifest",
        action="store_true",
        help="Explicitly regenerate after review of changed data",
    )
    args = ap.parse_args()
    verify_bytes(args.refresh_manifest)
    verify_claims()
    verify_research_tables()
    verify_links()
