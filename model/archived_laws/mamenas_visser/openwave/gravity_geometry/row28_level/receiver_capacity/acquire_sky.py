"""Rebuild the two projections from the DESI DR2 public checksummed chains."""

import argparse
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import json
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
RELEASE = "https://data.desi.lbl.gov/public/papers/y3/bao-cosmo-params"
MANIFEST = "dr2_vac_dr2_bao-cosmo-params_v1.0.sha256sum"
MANIFEST_HASH = "ec6614202355892f0d8b4c70934e73e215527d100faebc0ca0e5995d0b444910"
DATA = (
    "desi-bao-all_planck2018-lowl-TT-clik_planck2018-lowl-EE-clik_"
    "planck-NPIPE-highl-CamSpec-TTTEEE_planck-act-dr6-lensing"
)


def fetch(url, path, expected):
    if path.exists() and hashlib.sha256(path.read_bytes()).hexdigest() == expected:
        return
    part = path.with_suffix(".part")
    subprocess.run(
        [
            "curl",
            "-fsSL",
            "--retry",
            "3",
            "--connect-timeout",
            "15",
            "--max-time",
            "300",
            "-o",
            str(part),
            url,
        ],
        check=True,
    )
    if hashlib.sha256(part.read_bytes()).hexdigest() != expected:
        raise ValueError(f"Unrecognized release member {url}")
    part.replace(path)


def project(cache, hashes, job):
    model, chain = job
    member = f"cobaya/{model}/{DATA}/chain.{chain}.txt"
    file = cache / f"{model}.{chain}.txt"
    fetch(f"{RELEASE}/{member}", file, hashes[member])
    names = ["weight", "H0", "omegal"] + (["omk"] if model == "base_omegak" else [])
    with file.open() as stream:
        fields = stream.readline().lstrip("#").split()
        select = [fields.index(name) for name in names]
        lines = []
        for line in stream:
            if not line.strip() or line.lstrip().startswith("#"):
                continue
            values = line.split()
            if len(values) != len(fields):
                raise ValueError(f"Invalid record in {member}")
            lines.append(" ".join((str(chain), *(values[i] for i in select))))
    return model, member, " ".join(names), lines


def main(cache, write):
    cache.mkdir(parents=True, exist_ok=True)
    manifest = cache / MANIFEST
    fetch(f"{RELEASE}/{MANIFEST}", manifest, MANIFEST_HASH)
    hashes = {
        name.lstrip("*"): digest
        for digest, name in (
            line.split(maxsplit=1) for line in manifest.read_text().splitlines()
        )
    }
    jobs = [(model, i) for model in ("base", "base_omegak") for i in range(1, 5)]
    with ThreadPoolExecutor(4) as workers:
        results = list(workers.map(lambda job: project(cache, hashes, job), jobs))
    provenance = {
        "release": RELEASE,
        "manifest": MANIFEST,
        "manifest_sha256": MANIFEST_HASH,
        "members": {},
        "uncompressed_sha256": {},
    }
    for model, path in (
        ("base", HERE.parent / "bao-cmb-columns.txt.gz"),
        ("base_omegak", HERE / "curvature.txt.gz"),
    ):
        rows = [entry for entry in results if entry[0] == model]
        raw = (
            "# chain "
            + rows[0][2]
            + "\n"
            + "\n".join(line for _, _, _, lines in rows for line in lines)
            + "\n"
        ).encode()
        if write and not path.exists() and model == "base_omegak":
            path.write_bytes(gzip.compress(raw, mtime=0))
        if gzip.decompress(path.read_bytes()) != raw:
            raise ValueError(f"Projection differs on {model}")
        provenance["members"].update(
            {member: hashes[member] for _, member, _, _ in rows}
        )
        provenance["uncompressed_sha256"][model] = hashlib.sha256(raw).hexdigest()
        print(model, sum(len(entry[3]) for entry in rows), "rows", flush=True)
    receipt = HERE / "desi-source.json"
    if write and not receipt.exists():
        receipt.write_text(json.dumps(provenance, indent=2) + "\n")
    if json.loads(receipt.read_text()) != provenance:
        raise ValueError("DESI source receipt differs")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cache", type=Path, required=True)
    cli.add_argument("--write", action="store_true")
    opt = cli.parse_args()
    main(opt.cache, opt.write)
