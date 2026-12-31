"""Join fixed model readbacks and audit search denominators. No network calls."""

import pandas as pd

from ..pet.inputs import digest, require, save


def geometry(src, out, proteins):
    ref = pd.read_csv(src / "reference_geometry.csv")
    model = pd.read_csv(src / "geometry.csv")
    require(
        ref.groupby("pdb").size().to_dict() == {"4CG1": 1, "4CG2": 1, "4CG3": 77, "5ZOA": 1},
        "Check references",
    )
    names = set(proteins) | {"5ZOA", "TfCut2", "TfCut2-ICCG"}
    require(
        set(model.id) == names
        and len(model) == 78
        and not model.duplicated(["topology", "id"]).any()
        and set(model.topology) == {"free", "paired"},
        "Readback cohort",
    )
    require(
        model.coordinate_sha256.nunique() == 78 and model.max_readback_error_A.lt(0.002).all(),
        "Model files",
    )
    for key, group in model.groupby("id"):
        if key in proteins:
            require(group.sequence_sha256.eq(digest(proteins[key])).all(), "Pose mismatch")
        introduced = key.endswith(("-J", "-CC", "-ICCG"))
        require(group.introduced_sulfur_A.notna().eq(introduced).all(), "Unmatched sulfur pair")
        require(
            group.modeled_bridges.eq(group.topology.eq("paired") * (1 + int(introduced))).all(),
            "Topology mismatch",
        )
    metrics = [
        "Ser_His_A",
        "His_Asp_A",
        "CB204_CB253_A",
        "native_sulfur_A",
        "introduced_sulfur_A",
        "ca_rms_shift_A",
        "max_ca_shift_A",
        "catalytic_ca_rms_shift_A",
        "nonadjacent_heavy_pairs_lt_1p8_A",
        "Ser130_OG_SASA_A2",
        "four_residue_SASA_A2",
    ]
    rows = []
    fixed = model[model.id.isin(proteins)]
    controls = model[~model.id.isin(proteins)]
    groups = [("deposited", k, g) for k, g in ref.groupby("pdb")]
    groups.extend(("control", k, g) for k, g in controls.groupby("topology"))
    for arm in ["P", "J", "CC", "IG"]:
        groups.extend(
            (arm, k, g) for k, g in fixed[fixed.id.str.endswith("-" + arm)].groupby("topology")
        )
    for scope, k, g in groups:
        for metric in metrics:
            if metric not in g or g[metric].isna().all():
                continue
            v = g[metric].dropna()
            rows.append(
                {
                    "group": scope,
                    "state": k,
                    "metric": metric,
                    "n": len(v),
                    "minimum": v.min(),
                    "median": v.median(),
                    "maximum": v.max(),
                }
            )
    save(pd.DataFrame(rows), out, "geometry_summary")
    x = model.set_index(["id", "topology"])
    d = x.xs("paired", level=1)[metrics] - x.xs("free", level=1)[metrics]
    save(d.reset_index(), out, "topology_sensitivity")


def literature(src, out):
    meta = pd.read_csv(src / "literature_runs.csv", dtype=str).set_index("key")
    index = pd.read_csv(src / "literature_index.csv", dtype=str, keep_default_na=False)
    require(
        len(meta) == 26 and meta.index.is_unique and index.work.is_unique, "Bibliographic inventory"
    )
    keys = index.queries.map(lambda x: set(x.split("|")))
    # Zero-hit queries belong in the register, with no index membership.
    hits = meta.records.astype(int)
    require(hits.ge(0).all(), "Negative hit count")
    require(set().union(*keys) == set(hits[hits.gt(0)].index), "Query membership mismatch")
    queries = pd.read_csv(src / "searches.csv", dtype=str)
    require(meta.loc[queries.key].topic.tolist() == queries.topic.tolist(), "Search labels changed")
    require(meta.at["01", "query"] == meta.at["25", "query"], "Repeat query changed")
    rows = []
    selection = {}
    for k, record in meta.iterrows():
        mask = keys.map(lambda s, key=k: key in s)
        selection[k] = mask
        require(mask.sum() <= int(record.records), "More identifiers than hits")
        rows.append(
            {
                "key": k,
                "topic": record.topic,
                "raw_records": int(record.records),
                "distinct_ids": int(mask.sum()),
            }
        )
    save(pd.DataFrame(rows), out, "literature_scope")
    oa = selection["OA"]
    pmc = index.epmc.ne("")
    require((oa == index.openalex.ne("")).all() and (oa | pmc).all(), "Source membership")
    groups = {
        "union": oa | pmc,
        "epmc": pmc,
        "openalex": oa,
        "both": oa & pmc,
        "epmc_only": pmc & ~oa,
        "openalex_only": oa & ~pmc,
        "core_added": selection["25"] & ~selection["01"],
        "core_lost": selection["01"] & ~selection["25"],
    }
    flags = [
        "abstract_epmc",
        "enzyme",
        "design",
        "scaffold",
        "film_and_powder",
        "effect",
        "missing",
        "material",
    ]
    summary = []
    for label, mask in groups.items():
        x = index[mask]
        summary.append(
            dict(
                scope=label,
                distinct_ids=len(x),
                doi=x.work.str.startswith("doi:").sum(),
                **x[flags].astype(int).sum().to_dict(),
            )
        )
    save(pd.DataFrame(summary), out, "literature_overlap")

    prior = pd.read_csv(src / "comparators.csv")
    require(prior.doi.str.lower().is_unique and prior.notna().all().all(), "Comparator register")
    subset = index.set_index("work").reindex("doi:" + prior.doi.str.lower())
    matches = prior[["area", "label", "doi"]].copy()
    for label in ["epmc", "openalex", "queries"]:
        matches[label] = subset[label].fillna("").tolist()
    save(matches, out, "comparison_coverage")


def independent_sources(src, out, cards):
    z = pd.read_csv(src / "hydb_coverage.csv")
    require(len(z) == 36 and z.registry_and_observation_hashes.eq(6390).all(), "Registry size")
    t = cards[["id", "arm", "sequence_sha256", "evidence"]].merge(
        z, on=["id", "sequence_sha256"], validate="1:1"
    )
    require(len(t) == 36, "Unmatched proposal hashes")
    summary = (
        t.groupby("evidence")
        .agg(
            items=("id", "size"),
            fingerprints=("registry_and_observation_hashes", "first"),
            matches=("exact_digest", "sum"),
            observations=("observations", "sum"),
        )
        .reset_index()
    )
    m = pd.read_csv(src / "hydb_materials.csv")
    require(len(m) == 43 and (m.FILM + m.POUDRE).sum() == 4906, "HyDB material denominators")
    summary["source_identifiers_with_either"] = len(m)
    summary["source_identifiers_with_both"] = ((m.FILM > 0) & (m.POUDRE > 0)).sum()
    save(summary, out, "external_coverage")
    a = pd.read_csv(src / "lcc_composition.csv")
    w = a.pivot(index=["time_h", "material"], columns="enzyme", values=["percent", "spread"])
    require(w.shape == (6, 4) and w.notna().all().all(), "Product composition")
    diff = w["percent"]["LCC-LANL"] - w["percent"]["LCC-ICCG"]
    combined = w["spread"].sum(axis=1)
    b = pd.DataFrame(
        {
            "LANL_minus_ICCG_percentage_points": diff,
            "lower_spread_difference": diff - combined,
            "upper_spread_difference": diff + combined,
        }
    )
    b["separated"] = diff.abs() > combined
    save(b.reset_index(), out, "composition_contrast")
