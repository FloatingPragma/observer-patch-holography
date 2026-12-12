"""Rebuild posterior tables from public, hash-pinned releases."""

import argparse
import gzip
from hashlib import file_digest
from io import BytesIO
import json
from pathlib import Path
import subprocess
import sys
import tarfile

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "tilt_posterior"))
from project_archive import (  # noqa: E402
    ARCHIVE_SHA256, ARCHIVE_URL, MIRROR_URL, EXPECTED_ROWS, MEMBER_ROOT,
)

BASE = "https://data.desi.lbl.gov/public/papers/y3/bao-cosmo-params/"
DESI_LIST = "dr2_vac_dr2_bao-cosmo-params_v1.0.sha256sum"
DESI_PINS = json.loads((HERE / "desi_sha256.json").read_text())


def sha(path):
    with path.open("rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


def source(path, digest, urls, download):
    if path.is_file():
        if sha(path) != digest:
            raise ValueError(f"Bad local digest for {path.name}")
        return path
    if not download:
        raise FileNotFoundError(f"Supply {path.name} or enable --download")
    for url in urls:
        tmp = path.with_suffix(path.suffix + ".partial")
        proc = subprocess.run(["curl", "-fLsS", "--retry", "2", "-o", str(tmp), url])
        if proc.returncode == 0 and sha(tmp) == digest:
            tmp.replace(path)
            return path
        tmp.unlink(missing_ok=True)
    raise ValueError(f"Could not obtain verified {path.name}")


def project(stream, number, dark_energy, dest, extra=()):
    """Retain the exact original tokens, including repeated draws, in release order."""
    header = stream.readline().split()
    if header.pop(0) != b"#" or len(set(header)) != len(header):
        raise ValueError("Unrecognized chain header")
    idx = [header.index(key) for key in (b"weight", b"ns", b"H0", dark_energy, *extra)]
    count = 0
    for line in stream:
        if not line.strip() or line.startswith(b"#"):
            continue
        tokens = line.split()
        if len(tokens) != len(header):
            raise ValueError("Short chain row")
        dest.write(str(number).encode() + b" " + b" ".join(tokens[k] for k in idx) + b"\n")
        count += 1
    if count < 1:
        raise ValueError("Empty chain")
    return count


def tables(cache, download):
    for label, pins in DESI_PINS.items():
        dest = BytesIO()
        for number, (name, digest) in enumerate(sorted(pins.items()), 1):
            if not name.endswith(f"/chain.{number}.txt"):
                raise ValueError("Missing DESI chain")
            path = source(cache / f"{label}-chain.{number}.txt", digest, [BASE + name], download)
            with path.open("rb") as stream:
                fields = (b"omegam", b"rdrag") + ((b"chi2__BAO",) if label == "joint" else ())
                project(stream, number, b"omegal", dest, fields)
        yield label, dest.getvalue()

    path = source(cache / ARCHIVE_URL.rsplit("/", 1)[1], ARCHIVE_SHA256,
                  [MIRROR_URL, ARCHIVE_URL], download)
    # Only read streams. Never extract a path or evaluate an archive config.
    members = {f"{MEMBER_ROOT}.{k}.txt": k for k in EXPECTED_ROWS}
    tables = {}
    with tarfile.open(path, "r|gz") as archive:
        for entry in archive:
            if entry.name not in members:
                continue
            number = members[entry.name]
            if not entry.isfile() or number in tables:
                raise ValueError("Unexpected ACT tar member")
            dest = BytesIO()
            with archive.extractfile(entry) as stream:
                count = project(stream, number, b"omega_de", dest)
            if count != EXPECTED_ROWS[number]:
                raise ValueError("ACT row count")
            tables[number] = dest.getvalue()
    yield "ACT", b"".join(tables[k] for k in sorted(EXPECTED_ROWS))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path, help="directory for the raw releases, outside the repository")
    p.add_argument("--download", action="store_true")
    p.add_argument("--write", action="store_true", help="replace local projections after checking release digests")
    args = p.parse_args()
    args.cache.mkdir(parents=True, exist_ok=True)
    for label, plain in tables(args.cache, args.download):
        path = HERE / (label + ".txt.gz")
        if args.write:
            with path.open("wb") as f, gzip.GzipFile(filename="", mode="wb", fileobj=f, mtime=0) as out:
                out.write(plain)
        with gzip.open(path, "rb") as table:
            if plain != table.read():
                raise ValueError(f"Projection mismatch for {label}")
        print(f"{label} verified {plain.count(bytes([10]))} rows, including all initial rows")


if __name__ == "__main__":
    main()
