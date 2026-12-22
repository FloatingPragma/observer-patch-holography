"""Project the DESI release at fixed and free neutrino mass without losing chain weights."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "receiver_capacity"))
from acquire_sky import DATA, MANIFEST, MANIFEST_HASH, RELEASE, fetch  # noqa: E402

MODELS = ("base", "base_mnu", "base_mnu059")


def project(item, cache, hashes):
    model, number = item
    member = f"cobaya/{model}/{DATA}/chain.{number}.txt"
    local = cache / f"{model}.{number}.txt"
    fetch(f"{RELEASE}/{member}", local, hashes[member])
    with local.open() as stream:
        fields = stream.readline().lstrip("#").split()
        names = ["weight", "H0", "omegal", "rdrag"]
        if model != "base":
            names.append("mnu")
        ids = [fields.index(k) for k in names]
        lines = []
        for line in stream:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            record = line.split()
            if len(record) != len(fields):
                raise ValueError(member)
            vals = [record[i] for i in ids]
            if model == "base":
                vals.append("0.06")
            lines.append(" ".join((str(number), *vals)))
    return model, member, lines


def keep(path, raw, write, compressed=False):
    if write and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0) if compressed else raw)
    received = path.read_bytes()
    if (gzip.decompress(received) if compressed else received) != raw:
        raise ValueError(f"Different source or projection {path.name}")


def main(cache, write):
    cache.mkdir(parents=True, exist_ok=True)
    file = cache / MANIFEST
    fetch(f"{RELEASE}/{MANIFEST}", file, MANIFEST_HASH)
    hashes = dict(
        (p.lstrip("*"), h)
        for h, p in (s.split(maxsplit=1) for s in file.read_text().splitlines())
    )
    jobs = [(name, n) for name in MODELS for n in range(1, 5)]
    with ThreadPoolExecutor(4) as pool:
        runs = list(pool.map(lambda job: project(job, cache, hashes), jobs))
    report = {
        "release": RELEASE,
        "manifest_sha256": MANIFEST_HASH,
        "members": {},
        "projections": {},
    }
    for name in MODELS:
        cfg = f"cobaya/{name}/{DATA}/chain.input.yaml"
        dest = cache / (name + ".yaml")
        fetch(f"{RELEASE}/{cfg}", dest, hashes[cfg])
        keep(HERE / (name + ".yaml"), dest.read_bytes(), write)
        report["members"][cfg] = hashes[cfg]
        rows = ["# chain weight H0 omegal rdrag mnu"]
        for model, member, lines in runs:
            if model == name:
                report["members"][member] = hashes[member]
                rows.extend(lines)
        raw = ("\n".join(rows) + "\n").encode()
        report["projections"][name] = {
            "rows": len(rows) - 1,
            "raw_sha256": hashlib.sha256(raw).hexdigest(),
        }
        keep(HERE / (name + ".txt.gz"), raw, write, compressed=True)
        print(name, len(rows) - 1, flush=True)
    keep(
        HERE / "sky-source.json", (json.dumps(report, indent=2) + "\n").encode(), write
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cache", required=True, type=Path)
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    main(args.cache, args.write)
