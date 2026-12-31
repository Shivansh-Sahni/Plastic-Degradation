"""Read-only Europe PMC evidence surveillance. Raw API responses stay local."""

import argparse
import csv
import hashlib
import json
import subprocess
import time
from datetime import UTC, datetime
from pathlib import Path
from urllib.parse import urlencode

API = "https://www.ebi.ac.uk/europepmc/webservices/rest/search"
BASE = '(PETase OR PETases OR "PET hydrolase" OR "PET hydrolases" OR "PET depolymerase" OR (("polyethylene terephthalate" OR "poly(ethylene terephthalate)") AND (hydrolase OR cutinase OR depolymerase)))'


def query(key, terms):
    if key in {"01", "02", "25"}:
        topic = terms
    else:
        topic = f"{BASE} AND ({terms})"
    return f"TITLE_ABS:({topic}) AND FIRST_PDATE:[1990-01-01 TO 2026-12-31]"


def utc():
    return datetime.now(UTC).replace(microsecond=0).isoformat()


def fetch(search, cursor):
    url = (
        API
        + "?"
        + urlencode(
            {
                "query": search,
                "format": "json",
                "resultType": "core",
                "pageSize": 100,
                "cursorMark": cursor,
            }
        )
    )
    proc = subprocess.run(
        ["curl", "-fsSL", "--connect-timeout", "12", "--max-time", "60", "--retry", "2", url],
        capture_output=True,
        check=True,
    )
    return json.loads(proc.stdout)


def collect(out, key, topic, search):
    started = utc()
    cursor = "*"
    seen = set()
    results = []
    while cursor and cursor not in seen:
        seen.add(cursor)
        batch = fetch(search, cursor)
        hits = batch["hitCount"]
        for r in batch["resultList"]["result"]:
            results.append(
                {
                    f: r.get(f)
                    for f in [
                        "source",
                        "id",
                        "pmid",
                        "pmcid",
                        "doi",
                        "title",
                        "firstPublicationDate",
                        "pubYear",
                        "abstractText",
                        "isOpenAccess",
                    ]
                }
            )
        if len(results) >= hits:
            break
        cursor = batch.get("nextCursorMark")
        time.sleep(0.7)
    if len(results) != hits:
        raise ValueError(f"Retrieved {len(results)} of {hits} records")
    path = out / (key + ".json")
    body = json.dumps(results, sort_keys=True, ensure_ascii=False).encode()
    path.write_bytes(body)
    info = {
        "key": key,
        "topic": topic,
        "started": started,
        "finished": utc(),
        "query": search,
        "records": hits,
        "sha256": hashlib.sha256(body).hexdigest(),
    }
    (out / (key + ".meta")).write_text(json.dumps(info, sort_keys=True))
    print(key, topic, started, utc(), len(results), flush=True)


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=Path("runs/literature"))
    cli.add_argument(
        "--interval", type=int, default=0, help="Seconds between successive search starts"
    )
    cli.add_argument("--only", nargs="+")
    args = cli.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    with Path("data/frontier/searches.csv").open() as f:
        queries = [r for r in csv.DictReader(f) if not args.only or r["key"] in args.only]
    start = time.monotonic()
    failures = []
    for i, row in enumerate(queries):
        deadline = start + i * args.interval
        time.sleep(max(0, deadline - time.monotonic()))
        key = row["key"]
        try:
            collect(args.out, key, row["topic"], query(key, row["search"]))
        except (ValueError, KeyError, subprocess.CalledProcessError) as exc:
            failures.append(key)
            print(key, utc(), str(exc)[:250], flush=True)
    if failures:
        raise SystemExit("Failed keys " + " ".join(failures))


if __name__ == "__main__":
    main()
