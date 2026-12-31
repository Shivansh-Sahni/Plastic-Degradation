"""Check optional input bytes. Downloads occur only on explicit invocation."""

import argparse
from hashlib import sha256
from pathlib import Path
from urllib.request import urlopen


def check(root, kind, fetch=False):
    for line in Path("data/pet/optional_sources.txt").read_text().splitlines():
        sha, name, url = line.split()
        if (name.startswith("esm/")) != (kind == "esm"):
            continue
        path = root / name
        if not path.exists() and fetch:
            with urlopen(url, timeout=120) as r:
                payload = r.read(96 * 1024 * 1024)
            if sha256(payload).hexdigest() != sha:
                raise ValueError("Source has changed: " + url)
            path.parent.mkdir(parents=True, exist_ok=True)
            with path.open("xb") as handle:
                handle.write(payload)
        if sha256(path.read_bytes()).hexdigest() != sha:
            raise ValueError("Check hash for " + name)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("kind", choices=["esm", "structure"])
    parser.add_argument("--cache", type=Path, default=Path("runs/cache"))
    args = parser.parse_args()
    check(args.cache, args.kind, True)
