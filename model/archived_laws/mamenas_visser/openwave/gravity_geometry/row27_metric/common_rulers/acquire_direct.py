"""Independent literal single-contact confirmation using the original C++ formation routines."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import struct
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
DESIGN = "f3449de1c9ef2eac30ca2571d2c73eeb6684b848a2b8e50c91b01c3d92f86623"


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def run(threads):
    if sha(HERE / "DIRECT.md") != DESIGN:
        raise ValueError("Changed confirmation protocol")
    data = json.loads(gzip.decompress((HERE / "records.json.gz").read_bytes()))
    geom = data["geometry"]
    arr = []
    for family in geom["lines"]:
        for line in family:
            for component in (0, 1):
                arr.extend(v[component] for v in line)
    for a, b in ((0, 1), (1, 5), (0, 11), (5, 11)):
        for s in (0, 1):
            for row in geom["rotations"][f"{a}-{b}-{s}"]:
                arr.extend(row)
    jobs = []
    for d in (0, 1):
        for s in (0, 1):
            for release in (0, 1):
                for source in range(6):
                    n = (2**21 if source < 4 else 2**20) if not s else 2**18
                    seed = 46493017 + 93127 * d + 8191 * s + 277 * release + 37 * source
                    jobs.append((d, s, release, source, n, seed))
    with tempfile.TemporaryDirectory() as t:
        t = Path(t)
        reals = t / "material.bin"
        exe = t / "observer"
        reals.write_bytes(struct.pack("<" + "d" * len(arr), *arr))
        subprocess.run(
            [
                "c++",
                "-std=c++17",
                "-O3",
                "-ffp-contract=off",
                "-pthread",
                str(HERE / "direct.cpp"),
                "-o",
                str(exe),
            ],
            check=True,
        )
        out = subprocess.check_output(
            [str(exe), str(reals), str(threads)],
            input="".join(" ".join(map(str, j)) + "\n" for j in jobs),
            text=True,
        ).splitlines()
    banks = {}
    for (d, s, r, i, n, seed), line in zip(jobs, out, strict=True):
        values = list(map(int, line.split()))
        if sum(values[:16]) != n or sum(values[16:]) != n:
            raise ValueError("Missing complete literal history")
        name = f"{('AB', 'BA')[d]}-{s}-{r}-{('p0', 'p1', 'p2', 'p3', 'low', 'high')[i]}"
        banks[name] = {
            "n": n,
            "seed": seed,
            "words": values[:16],
            "labels": values[16:],
        }
    return dict(
        design_sha256=DESIGN,
        kernel_sha256=sha(HERE / "direct.cpp"),
        native_source_sha256=sha(HERE.parents[1] / "native_signal/propagation.cpp"),
        histories=sum(j["n"] for j in banks.values()),
        jobs=banks,
    )


if __name__ == "__main__":
    pp = argparse.ArgumentParser(description=__doc__)
    pp.add_argument("--threads", type=int, default=4)
    pp.add_argument("--write", action="store_true")
    opts = pp.parse_args()
    result = run(opts.threads)
    path = HERE / "direct-counts.json"
    if opts.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    elif result != json.loads(path.read_bytes()):
        raise ValueError("Literal words differ")
    print(result["histories"], "fully sampled four-booking histories")
