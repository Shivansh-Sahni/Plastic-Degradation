"""Bounded identity audit against local, date-stamped PET reference collections."""

import argparse
from pathlib import Path

import pandas as pd
from Bio import SeqIO
from check_hydb import check_hydb
from rapidfuzz import process
from rapidfuzz.distance.Levenshtein import distance

from plastic_degradation.frontier.cohort import panel
from plastic_degradation.pet.inputs import digest, erickson, require, save

UNIPROT = "ada9f78bee5fab4796eaa99abb661bc303602a82549754fcd4a7b202430372e0"
PANDA = "490d889239cb0ddcc33aa02f80a1a964e6b811b8fd3c0df14b0eab18a7d23161"


def audit(cohort, groups):
    records = []
    for label, raw in groups.items():
        ref = sorted(set(raw))
        require(all(s and s == s.strip() for s in ref), "Whitespace in reference")
        for key, s in sorted(cohort.items()):
            if not key.endswith(("-CC", "-IG")):
                continue
            nearest, ed, _ = process.extractOne(s, ref, scorer=distance)
            records.append(
                {
                    "id": key,
                    "sequence_sha256": digest(s),
                    "collection": label,
                    "records": len(raw),
                    "distinct": len(ref),
                    "exact": int(s in ref),
                    "embedded": sum(s in z for z in ref),
                    "minimum_edit_distance": ed,
                    "reference_length": len(nearest),
                    "nearest_example_sha256": digest(nearest),
                }
            )
    return pd.DataFrame(records)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--uniprot", type=Path, required=True)
    p.add_argument("--hydb", type=Path, required=True)
    p.add_argument("--panda", type=Path, required=True)
    p.add_argument("--out", type=Path, default=Path("runs/frontier-features"))
    args = p.parse_args()
    require(digest(args.panda.read_bytes()) == PANDA, "Wrong PANDA input")
    require(digest(args.uniprot.read_bytes()) == UNIPROT, "Reference snapshot changed")
    ref = [str(r.seq) for r in SeqIO.parse(args.uniprot, "fasta")]
    require(len(ref) == 13147, "Unexpected UniProt result")
    src = Path("data/pet")
    frame = pd.read_excel(args.panda, "PANDA")
    nb = pd.read_excel(src / "norton_baker.xlsx", "designs").aa.dropna()
    old = pd.read_csv("data/processed/complete_data.csv", usecols=["Sequence"]).Sequence
    db = pd.read_csv("data/raw/plasticdb/degraders_list.tsv", sep="\t", usecols=["Sequence"])
    groups = {
        "UniProt_2026_04": ref,
        "PANDA_resolved": frame.clean_AAseq_resolved.dropna().tolist(),
        "Norton_Baker": nb.tolist(),
        "Erickson": list(erickson(src)[0].values()),
        "historical": old.tolist(),
        "PlasticDB": db.Sequence.dropna().tolist(),
    }
    probes = panel(src)[1]
    groups["HyDB_v1p9"] = check_hydb(args.hydb, probes, args.out)
    result = audit(probes, groups)
    save(result, args.out, "neighbors")
    print(
        result.groupby("collection")
        .agg(
            {
                "records": "first",
                "distinct": "first",
                "embedded": "sum",
                "minimum_edit_distance": ["min", "max"],
            }
        )
        .to_string()
    )


if __name__ == "__main__":
    main()
