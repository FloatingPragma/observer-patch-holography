"""Recover the survey's own BAO log likelihood for every original joint sample."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import tempfile

from acquire_surveys import get, retain

HERE = Path(__file__).resolve().parent
URL = "https://data.desi.lbl.gov/public/papers/y3/bao-cosmo-params"


def project(cache, key, config, members, columns, write):
    out = bytearray(("# chain " + " ".join(columns) + "\n").encode())
    used = {}
    for n in range(1, 5):
        name = next(m for m in members if m.endswith(f"/chain.{n}.txt") and config(m))
        dest = f"{key}.{n}.txt" if key == "base" else f"cmb_only-{n}.txt"
        _, rec = get(cache, dest, f"{URL}/{name}", None)
        if rec["sha256"] != members[name]:
            raise ValueError(f"Changed original chain {name}")
        used[name] = rec["sha256"]
        with (cache / dest).open("rb") as f:
            fields = next(f).decode().lstrip("#").split()
            inds = [fields.index(col) for col in columns]
            if key == "base":
                actual = next(
                    i
                    for i, col in enumerate(fields)
                    if col.startswith("chi2__desi_y3_") and col.endswith("desi_bao_all")
                )
            for line in f:
                v = line.split()
                if not v:
                    continue
                if len(v) != len(fields) or (
                    key == "base" and v[actual] != v[inds[-1]]
                ):
                    raise ValueError("Likelihood or parameter label mismatch")
                out.extend(b" ".join([str(n).encode(), *(v[i] for i in inds)]) + b"\n")
    buf = bytes(out)
    if key == "base":
        retain(HERE / "tables/joint-likelihood.txt.gz", buf, write, True)
    elif buf != gzip.decompress(
        (HERE.parent / "observer_comparisons/cmb_only.txt.gz").read_bytes()
    ):
        raise ValueError("Microwave-only projection disagrees with primary chains")
    return {"primary_sha256": used, "projected_sha256": hashlib.sha256(buf).hexdigest()}


def run(raw, cmb, write):
    src = json.loads((HERE.parent / "distributed_records/sky-source.json").read_bytes())
    original = json.loads(
        (HERE.parent / "observer_comparisons/input-hashes.json").read_bytes()
    )
    (HERE / "tables").mkdir(exist_ok=True)
    vals = {
        "joint": project(
            raw,
            "base",
            lambda k: k.startswith("cobaya/base/"),
            src["members"],
            ["weight", "H0", "omegal", "rdrag", "omegam", "chi2__BAO"],
            write,
        ),
        "CMB": project(
            cmb,
            "cmb",
            lambda k: "/planck2018" in k,
            original["source_sha256"],
            ["weight", "H0", "omegal", "rdrag", "omegam"],
            write,
        ),
    }
    p = HERE / "cmb-inputs.json"
    if write and not p.exists():
        p.write_text(json.dumps(vals, indent=2) + "\n")
    if json.loads(p.read_bytes()) != vals:
        raise ValueError("CMB provenance mismatch")
    print(
        "Eight official DESI chain files verified; both original chi-square columns match on every joint row."
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--joint-cache", type=Path)
    ap.add_argument("--cmb-cache", type=Path)
    ap.add_argument("--write", action="store_true")
    a = ap.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        run(a.joint_cache or Path(tmp), a.cmb_cache or Path(tmp), a.write)
