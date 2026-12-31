"""Read selected tables from the frozen HyDB deposit. No archive code is run."""

from zipfile import ZipFile

import pandas as pd

from plastic_degradation.pet.inputs import digest, require, save

HYDB = "96c5672604328b63a617525b989f19243f0105137c681402c46ad75badd93506"


def read(z, name):
    with z.open("HyDB_public_v0.1.120/" + name + ".tsv") as f:
        return pd.read_csv(f, sep="\t", dtype=str, keep_default_na=False)


def check_hydb(archive, proteins, out):
    require(digest(archive.read_bytes()) == HYDB, "Expected HyDB 1.9")
    with ZipFile(archive) as z:
        seq = read(z, "tables/HyDB_sequences")
        registry = read(z, "registry/registry_sequences")
        obs = read(z, "tables/HyDB_observations")
    require((len(seq), len(registry), len(obs)) == (6040, 2850, 40929), "HyDB release mismatch")
    strings = []
    keys = set(obs.sequence_sha256) - {""}
    for d, key in [(seq, "normalized_sequence_sha256"), (registry, "sha256")]:
        keys.update(d[key])
        allowed = d[d.redistributable.eq("YES") & d.sequence.ne("")]
        require(allowed.sequence.map(digest).eq(allowed[key]).all(), "HyDB residue hash mismatch")
        strings.extend(allowed.sequence)
    require(len(keys) == 6390 and len(set(strings)) == 6245, "Unexpected HyDB identifiers")
    rows = []
    for name, s in proteins.items():
        rows.append(
            {
                "id": name,
                "sequence_sha256": digest(s),
                "registry_and_observation_hashes": len(keys),
                "exact_digest": digest(s) in keys,
                "observations": obs.sequence_sha256.eq(digest(s)).sum(),
            }
        )
    save(pd.DataFrame(rows), out, "hydb_coverage")
    a = obs[obs.counts_direct_pet.eq("YES") & obs.substrate_form.isin(["FILM", "POUDRE"])]
    require(a.is_duplicate.eq("NO").all(), "Duplicate direct rows")
    count = a.groupby(["doi", "substrate_form"]).size().unstack(fill_value=0)
    save(count.reset_index(), out, "hydb_materials")
    x = a[
        a.doi.eq("10.1021/acscatal.4c04321")
        & a.measurement.eq("% TPA of released aromatic monomers")
    ].copy()
    require(
        len(x) == 12 and x.temperature_c.eq("68").all() and x.unit.eq("%").all(),
        "Check LCC composition endpoint",
    )
    x["material"] = x.substrate.map(
        {
            "amorphous PET film coupons (2.9% w/v)": "F",
            "amorphous PET powder (cryo-milled, 2.9% w/v)": "A",
            "high-crystallinity PET powder (2.9% w/v)": "C",
        }
    )
    x[["percent", "spread"]] = x.value.str.split("±", expand=True).astype(float)
    view = x[["enzyme", "material", "time_h", "percent", "spread"]].sort_values(
        ["enzyme", "time_h", "material"]
    )
    require(
        view.material.notna().all() and not view.duplicated(["material", "time_h", "enzyme"]).any(),
        "Product identity",
    )
    save(view, out, "lcc_composition")
    return strings
