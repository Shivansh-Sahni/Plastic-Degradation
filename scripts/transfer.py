"""Historical label score, withholding every joint component containing a D1/D2 sequence."""

import argparse
from pathlib import Path
from tempfile import TemporaryDirectory

import pandas as pd

from plastic_degradation.dataset import load_training
from plastic_degradation.homology_benchmark import (
    cluster_sequences,
    make_pipeline,
    write_unique_fasta,
)
from plastic_degradation.pet.inputs import digest, erickson, require, save, verify_files


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=Path("runs/features"))
    args = ap.parse_args()
    src = Path("data/pet")
    verify_files(src)
    seq, film, *_ = erickson(src)
    raw = load_training(Path("data/processed/complete_data.csv"))
    with TemporaryDirectory() as temp:
        work = Path(temp)
        f = work / "joint.fa"
        train = write_unique_fasta(raw, f)
        extra = sorted(set(seq.values()) - set(train.Sequence))
        with f.open("a") as h:
            for s in extra:
                h.write(f">{digest(s)}\n{s}\n")
        mapping, _ = cluster_sequences(f, 0.30, work)
        require(len(mapping) == len(train) + len(extra), "Missing sequences")
    protected = {mapping[digest(v)] for v in seq.values()}
    train["component"] = train.sequence_sha256.map(mapping)
    omitted = train.component.isin(protected)
    save(train.loc[omitted, ["sequence_sha256", "component", "Degradation"]], args.out, "withheld")
    keep = train.loc[~omitted]
    require(set(keep.Sequence).isdisjoint(seq.values()), "Leakage")
    model = make_pipeline(c=1.0)
    model.fit(keep.Sequence, keep.Degradation)
    query = pd.DataFrame(
        [(k, v) for k, v in seq.items() if k.isdigit() and k in film.enzyme.unique()],
        columns=["enzyme", "sequence"],
    )
    query["component"] = query.sequence.map(lambda s: mapping[digest(s)])
    query["source_score"] = model.predict_proba(query.sequence)[:, 1]
    query["exact_in_original"] = query.sequence.isin(train.Sequence)
    print(f"Excluded {omitted.sum()} including {train.loc[omitted, 'Degradation'].sum()} label 1")
    save(query.drop(columns="sequence"), args.out, "source_scores")


if __name__ == "__main__":
    main()
