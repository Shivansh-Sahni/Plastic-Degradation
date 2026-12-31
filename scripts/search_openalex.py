"""Independent PET bibliography check. No key, account, or paywalled content required."""

import argparse
import hashlib
import json
import subprocess
import time
from datetime import UTC, datetime
from pathlib import Path
from urllib.parse import urlencode

API = "https://api.openalex.org/works"
FILTER = (
    "from_publication_date:1990-01-01,to_publication_date:2026-12-31,"
    'title_and_abstract.search:"PET hydrolase" OR "PET hydrolases" OR "PETase" OR "PETases" OR "PET depolymerase"'
)


def main(out):
    out.mkdir(parents=True, exist_ok=True)
    pages = []
    results = []
    start = datetime.now(UTC).replace(microsecond=0)
    for page in range(1, 11):
        params = {
            "filter": FILTER,
            "select": "id,title,doi,publication_date,type",
            "per_page": 200,
            "page": page,
        }
        raw = subprocess.run(
            ["curl", "-fsSL", "--max-time", "60", "--retry", "2", API + "?" + urlencode(params)],
            check=True,
            capture_output=True,
        )
        resp = json.loads(raw.stdout)
        pages.append(resp["meta"]["count"])
        results.extend(resp["results"])
        if len(results) >= pages[0]:
            break
        time.sleep(1)
    if set(pages) != {len(results)} or len({r["id"] for r in results}) != len(results):
        raise ValueError("OpenAlex changed during pagination. Inspect the responses.")
    body = json.dumps(results, sort_keys=True, ensure_ascii=False).encode()
    info = {
        "key": "OA",
        "topic": "openalex",
        "query": FILTER,
        "started": start.isoformat(),
        "finished": datetime.now(UTC).replace(microsecond=0).isoformat(),
        "records": len(results),
        "sha256": hashlib.sha256(body).hexdigest(),
    }
    (out / "OA.json").write_bytes(body)
    (out / "OA.meta").write_text(json.dumps(info, sort_keys=True))
    print(info["records"], "records", len(pages), "pages")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--out", type=Path, default=Path("runs/literature"))
    main(p.parse_args().out)
