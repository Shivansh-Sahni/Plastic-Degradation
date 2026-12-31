"""Reproduce the selection effect and link archived observations to assay records."""

import pandas as pd

from .inputs import digest, require, save


def run(src, out, seq, film, panel):
    data = src.parent
    raw = pd.read_csv(
        data / "raw/plasticdb/degraders_list.tsv", sep="\t", dtype=str, keep_default_na=False
    )
    raw["record"] = raw.index + 2
    flag = "Degradation extrapolated from enzyme"
    flags = {v: set(raw.loc[raw[flag] == v, "Sequence"]) - {""} for v in ["No", "Yes"]}
    train = pd.read_csv(data / "processed/complete_data.csv", dtype=str, keep_default_na=False)
    old = pd.read_csv(
        data / "raw/PlasticDB & PMDB Enzyme Information.csv", dtype=str, keep_default_na=False
    )
    require(
        len(old) == 8499 and old.iloc[8280].Identifier == "00001", "Unexpected archive boundary"
    )
    # The historical training export did not carry the PMBD plastic column forward.
    replay = old.copy()
    replay.loc[:8279, "Plastic"] = ""
    mask = replay.Sequence.isin(flags["No"])
    kept = replay[~mask].reset_index(drop=True)
    pos = train[train.Degradation == "1"].reset_index(drop=True)
    keys = ["Organism", "Sequence", "Plastic"]
    require(kept[keys].equals(pos[keys]), "Ordered historical replay failed")
    pt = raw[raw.Plastic.eq("PET")].copy()
    linked = pt[pt.Sequence.ne("")].copy()
    petrows = pos[pos.Plastic.str.split().apply(lambda v: "PET" in v)]
    refs = pd.read_csv(src / "reference_map.csv", keep_default_na=False)
    linked["source_sha256"] = linked.Ref.map(digest)
    linked = linked.merge(refs, on="source_sha256", how="left", validate="m:1")
    require(
        linked.ref_id.notna().all() and linked.ref_id.nunique() == len(refs), "Reference coverage"
    )
    linked["sequence_sha256"] = linked.Sequence.map(digest)
    linked["in_training"] = linked.Sequence.isin(train.Sequence)
    linked["PET_label"] = linked.Sequence.isin(petrows.Sequence)
    linked["row_flag"] = linked[flag]
    linked["any_No"] = linked.Sequence.isin(flags["No"])
    linked["mixed_flags"] = linked.Sequence.isin(flags["No"] & flags["Yes"])
    why = (
        raw[raw[flag].eq("No")]
        .groupby("Sequence")
        .Plastic.apply(lambda x: "|".join(sorted(set(x))))
    )
    linked["No_polymers"] = linked.Sequence.map(why).fillna("")
    linked["D1"] = linked["Paper id"].str.extract(r"^PETcan(\d{3})$", expand=False).fillna("")
    assigned = linked[linked.D1.ne("")]
    require(
        len(assigned) == 24
        and all(seq[k] == s for k, s in zip(assigned.D1, assigned.Sequence, strict=True)),
        "Construct mismatch",
    )
    require(
        set(linked.loc[~linked.PET_label, "Sequence"])
        == set(linked.loc[linked.any_No, "Sequence"]),
        "Inconsistent removal",
    )
    linked["role_note"] = (
        linked["Enzyme ID"]
        .map(
            {
                "00083": "PETase",
                "00084": "MHETase, separate intermediate endpoint",
                "00183": "Ple629",
                "00184": "Ple628",
            }
        )
        .fillna("")
    )
    cols = [
        "record",
        "Enzyme ID",
        "GenbankID",
        "sequence_sha256",
        "Enzyme",
        "Isolation environment",
        "Evidence",
        "Plastic used",
        "row_flag",
        "any_No",
        "mixed_flags",
        "No_polymers",
        "in_training",
        "PET_label",
        "ref_id",
        "doi",
        "D1",
        "role_note",
    ]
    save(linked[cols], out, "pet_ledger")
    save(linked[~linked.PET_label][cols], out, "omitted")
    stages = [
        ("combined archive", old),
        ("removed by sequence rule", old[mask]),
        ("retained label 1", kept),
        ("all PET associations", pt),
        ("PET rows with sequence", linked),
        ("PET source rows retained", linked[linked.PET_label]),
        ("PET source rows lost", linked[~linked.PET_label]),
        ("PET labels in training", petrows),
        ("marine field in sequenced PET rows", linked[linked["Isolation environment"] == "Marine"]),
    ]
    save(
        pd.DataFrame(
            [(name, len(x), x.Sequence.replace("", pd.NA).nunique()) for name, x in stages],
            columns=["stage", "rows", "distinct_nonempty_sequences"],
        ),
        out,
        "flow",
    )
    meta = []
    for k, s in seq.items():
        v = film[film.enzyme == k]
        source = assigned[assigned.D1 == k]
        meta.append(
            {
                "enzyme": k,
                "kind": "candidate"
                if k.isdigit()
                else "control"
                if k in ["BTA-1", "LCC", "LCC ICCG", "LCC WCCG", "IsPETase", "W159H/S238F"]
                else "variant",
                "sequence_sha256": digest(s),
                "length": len(s),
                "plasticdb_id": "|".join(source["Enzyme ID"]),
                "D3_cells": len(v),
                "D3_nonzero": (v.mg_L > 0).sum() if len(v) else None,
                "D3_max": v.mg_L.max(),
                "D6_cells": panel.enzyme.eq(k).sum(),
            }
        )
    save(pd.DataFrame(meta), out, "construct_map")
    env = (
        linked.groupby("Isolation environment")
        .agg(
            rows=("record", "size"),
            sequences=("sequence_sha256", "nunique"),
            retained=("PET_label", "sum"),
        )
        .reset_index()
    )
    save(env, out, "environment")
    counts = (
        linked.groupby("ref_id")
        .agg(
            rows=("record", "size"),
            sequences=("sequence_sha256", "nunique"),
            lost_rows=("any_No", "sum"),
        )
        .reset_index()
    )
    save(refs.drop(columns="source_sha256").merge(counts, on="ref_id"), out, "source_review")


def matrices(src, out):
    d = pd.read_csv(src / "matrices.csv")
    total = d.TPA_mM + d.MHET_mM
    require((abs(total - d.reported_total_mM) < 0.011).all(), "Transcription mismatch")
    d["mhet_mol_pct"] = 100 * d.MHET_mM / total
    d["net_total_mM"] = None
    for (_, dose), x in d.groupby(["medium", "enzyme_ug"]):
        if len(x) == 2:
            v = x.set_index("added_fiber_mg").reported_total_mM
            d.loc[x[x.added_fiber_mg.eq(10)].index, "net_total_mM"] = v[10] - v[0]
    save(d, out, "matrix_context")
