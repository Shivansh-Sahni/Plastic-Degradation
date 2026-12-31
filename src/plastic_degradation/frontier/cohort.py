"""Reconstitute the two missing corners of nine specific published TfCut2 comparisons."""

import hashlib
import json
from pathlib import Path

import pandas as pd
from Bio.SeqUtils.ProtParam import ProteinAnalysis

from ..pet.inputs import digest, require, save, verify_files

# Shorthand labels are stable and tied to the specific final-round contrasts.
PAIRS = (
    ("E5BBQ3_b.45_rd_h90_ba_10_13", "E5BBQ3_b.45_rd_h90_ba_10_13_ICCG"),
    ("TfCut2_b.45_h90_t.33_i2200_12_1", "Tf_b.45_h90_t.33_i2200_12_1_ICCG"),
    ("TfCut2_b.45_h90_t.33_i2200_12_19", "Tf_dr2_1219_ICCG"),
    ("TfCut2_b.45_h90_t.5_i2200_16_6", "Tf_dr2_166_ICCG"),
    ("TfCut2_b.45_h90_t.5_i4400_10_26", "Tf_dr2_1026_ICCG"),
    ("TfCut2_b.45_h90_t.5_i4400_11_45", "Tf_b.45_h90_t.5_i4400_11_45_ICCG"),
    ("TfCut2_b.45_h90_t.5_i4400_11_53", "Tf_dr2_1153_ICCG"),
    ("TfCut2_b.45_h90_t.5_i4400_11_59", "Tf_dr2_1159_ICCG"),
    ("TfCut2_b.45_h90_t.5_i4400_14_88", "Tf_b.45_h90_t.5_i4400_14_88_ICCG"),
)
SCOPES = ("P", "CC", "IG", "J")


def differences(a, b):
    return tuple(i for i, (u, v) in enumerate(zip(a, b, strict=True), 1) if u != v)


def four_letters(s):
    return "".join(s[i - 1] for i in (92, 204, 209, 253))


def panel(root):
    """Closed factorial completion, with no score or phenotype used to choose a sequence."""
    verify_files(root)
    records = pd.read_excel(root / "norton_baker.xlsx", "designs")
    d = records.loc[records.rnd.eq("RND5")].set_index("sample_id")
    require(d.index.is_unique, "Repeated final sample ID")
    assay = pd.read_excel(root / "norton_baker.xlsx", "activity")
    counts = assay[assay.rnd.eq("RND5")].groupby("sample_id").size()
    full = d.loc[
        d.category.eq("evdesign")
        & d.original_scaffold.eq("TfCut2")
        & d.index.isin(counts[counts.eq(32)].index)
    ]
    source = set(records.aa.dropna())
    require(len(full) == 81 and full.aa.nunique() == 81, "Final comparison set changed")
    wt = d.at["TfCut2_WT", "aa"]
    rows = []
    proteins = {}
    for i, (parent, joint) in enumerate(PAIRS, 1):
        family = f"PF{i:02d}"
        p = full.at[parent, "aa"]
        j = full.at[joint, "aa"]
        require(
            full.at[joint, "parent_sample_id"] == parent
            and full.at[joint, "initial_iccg_addition"] == 1,
            "Source lineage changed",
        )
        require(
            len(p) == 261 and differences(p, j) == (92, 204, 209, 253), "Unexpected source contrast"
        )
        require(
            four_letters(p) == ("QNFE" if i == 5 else "QDFE") and four_letters(j) == "GCIC",
            "Unexpected endpoints",
        )
        # Two coupled historical comparisons. Retain the two C positions together.
        cc = p[:203] + j[203] + p[204:252] + j[252] + p[253:]
        ig = p[:91] + j[91] + p[92:208] + j[208] + p[209:]
        require(differences(p, cc) == differences(ig, j) == (204, 253), "CC reconstruction")
        require(differences(p, ig) == differences(cc, j) == (92, 209), "IG reconstruction")
        for arm, s in zip(SCOPES, [p, cc, ig, j], strict=True):
            observed = arm in ("P", "J")
            require(observed == (s in source), "Source match classification changed")
            require(
                "".join(s[k - 1] for k in (130, 176, 208, 241, 259)) == "SDHCC",
                "TfCut2 markers changed",
            )
            key = family + "-" + arm
            proteins[key] = s
            pa = ProteinAnalysis(s)
            rows.append(
                {
                    "id": key,
                    "background": family,
                    "arm": arm,
                    "sequence_sha256": digest(s),
                    "evidence": "source_measurement" if observed else "unmeasured_proposal",
                    "source_label": {"P": parent, "J": joint}.get(arm, ""),
                    "parent_label": parent,
                    "joint_label": joint,
                    "length": len(s),
                    "aligned_differences_vs_TfCut2": len(differences(s, wt)),
                    "distance_from_P": len(differences(s, p)),
                    "distance_from_J": len(differences(s, j)),
                    "site_state_92_204_209_253": four_letters(s),
                    "cysteines": s.count("C"),
                    "other_cysteines": s.count("C") - 2 - 2 * (arm in ("CC", "J")),
                    "theoretical_mass_Da": pa.molecular_weight(),
                    "theoretical_pI": pa.isoelectric_point(),
                    "charge_pH7": pa.charge_at_pH(7.0),
                    "mean_hydropathy": pa.gravy(),
                    "nearest_source_distance": min(
                        len(differences(s, r)) for r in sorted(source) if len(r) == 261
                    ),
                }
            )
    require(len(set(proteins.values())) == 36, "Duplicate corner across families")
    measured = {"MEASURED_" + digest(seq): seq for seq in full.aa}
    targets = {key: s for key, s in proteins.items() if key.endswith(("-CC", "-IG"))}
    combined = {**measured, **targets}
    require(len(combined) == 99 and len(set(combined.values())) == 99, "Unexpected input count")
    return pd.DataFrame(rows), proteins, combined


def model_input(combined):
    return json.dumps(combined, sort_keys=True, separators=(",", ":")).encode()


def fasta(proteins):
    lines = []
    for key, seq in sorted(proteins.items()):
        if key.endswith(("-CC", "-IG")):
            lines.append(f">{key} unmeasured_TfCut2_hypothesis sha256={digest(seq)}")
            lines.extend(seq[i : i + 60] for i in range(0, len(seq), 60))
    return "\n".join(lines) + "\n"


def run(src, out):
    cards, proteins, combined = panel(src)
    save(cards, out, "corners")
    (out / "proposals.fasta").write_text(fasta(proteins))
    return cards, proteins, combined


if __name__ == "__main__":
    target = Path("runs/frontier-input.json")
    target.parent.mkdir(exist_ok=True, parents=True)
    payload = model_input(panel(Path("data/pet"))[2])
    target.write_bytes(payload)
    print(target, hashlib.sha256(payload).hexdigest())
