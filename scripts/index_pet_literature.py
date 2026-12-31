"""Join the two public searches by DOI. Retain identifiers and topic flags only."""

import argparse
import csv
import hashlib
import json
import re
from pathlib import Path

from search_openalex import FILTER
from search_pet_literature import query

FLAGS = {
    "enzyme": r"\b(?:[a-z-]*petases?|pet[ -]+(?:hydrolases?|depolymerases?)|tfcut2?|lcc[ -]?iccg|iccg|phl7)\b",
    "design": r"\b(?:generat(?:ive|ion|ed)|recombin(?:ation|ant)|de novo|language models?|redesign\w*|engineer\w*|design\w*|mutagenesis|directed evolution)\b",
    "scaffold": r"\b(?:tf[ -]?cut[ -]?2?|thermobifida fusca|iccg|lcc[ -]?iccg)\b",
    "film_and_powder": r"^(?=.*\bfilms?\b)(?=.*\bpowders?\b)",
    "effect": r"\b(?:epista\w+|mutant cycle\w*|rank(?:ing)? reversals?|oppos(?:ing|ite) (?:directions?|effects?)|sign changes?|rank order\w*|antagonistic pleiotropy)\b",
    "missing": r"\b(?:unmeasured|missing (?:data|values?|measurements?)|incomplete (?:data|profiles?|landscape\w*)|partial (?:order\w*|information)|estimability|identifiability|interval arithmetic|assay (?:selection|budget\w*)|adaptive (?:screen\w*|sampl\w*)|optimal experimental design|value of information)\b",
    "material": r"\b(?:powders?|films?|amorphous|crystallinity|substrate forms?|morpholog\w*|textile\w*)\b",
}


def specs():
    with Path("data/frontier/searches.csv").open() as f:
        terms = {r["key"]: (r["topic"], query(r["key"], r["search"])) for r in csv.DictReader(f)}
    if len(terms) != 25 or terms["01"][1] != terms["25"][1]:
        raise ValueError("Search register changed")
    terms["OA"] = ("openalex", FILTER)
    return terms


def checked(folder, key, spec):
    info = json.loads((folder / (key + ".meta")).read_text())
    raw = (folder / (key + ".json")).read_bytes()
    if (info["topic"], info["query"]) != spec or info["key"] != key:
        raise ValueError("Query changed for " + key)
    records = json.loads(raw)
    uids = {(r.get("source"), r["id"]) for r in records}
    if (
        hashlib.sha256(raw).hexdigest() != info["sha256"]
        or len(records) != info["records"]
        or len(records) != len(uids)
    ):
        raise ValueError("Incomplete metadata for " + key)
    return info, records


def process(sources):
    info = []
    index = {}
    texts = {}
    titles = {}
    for key, (topic, terms) in specs().items():
        if key not in sources:
            continue
        meta, records = checked(sources[key], key, (topic, terms))
        info.append(meta)
        for r in records:
            doi = (r.get("doi") or "").lower().strip().removeprefix("https://doi.org/")
            oa = key == "OA"
            source = r["id"].split("/")[-1] if oa else r["source"] + ":" + r["id"]
            uid = "doi:" + doi if doi else ("oa:" if oa else "epmc:") + source
            paper = index.setdefault(
                uid,
                {
                    "work": uid,
                    "year": str(r.get("pubYear") or (r.get("publication_date") or "")[:4]),
                    "epmc": set(),
                    "openalex": set(),
                    "abstract_epmc": 0,
                    "queries": set(),
                },
            )
            paper["openalex" if oa else "epmc"].add(source)
            paper["queries"].add(key)
            title = r.get("title") or ""
            abstract = r.get("abstractText") or ""
            paper["abstract_epmc"] |= int(bool(abstract))
            titles.setdefault(uid, title)
            texts.setdefault(uid, set()).add(title + " " + abstract)
    rows = []
    for uid, d in sorted(index.items()):
        row = {k: "|".join(sorted(v)) if isinstance(v, set) else v for k, v in d.items()}
        s = " ".join(sorted(texts[uid])).lower()
        plain = re.sub(r"<[^>]+>", " ", s)
        row.update({k: int(bool(re.search(v, plain, re.DOTALL))) for k, v in FLAGS.items()})
        rows.append(row)
    return info, rows, titles


def write(out, name, rows):
    with (out / (name + ".csv")).open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=Path, default=Path("runs/literature"))
    parser.add_argument("--out", type=Path, default=Path("runs/literature-index"))
    args = parser.parse_args()
    args.out.mkdir(exist_ok=True, parents=True)
    info, rows, _ = process(dict.fromkeys(specs(), args.cache))
    write(args.out, "literature_runs", info)
    write(args.out, "literature_index", rows)
    print(len(info), "searches", len(rows), "distinct identifiers")


if __name__ == "__main__":
    main()
