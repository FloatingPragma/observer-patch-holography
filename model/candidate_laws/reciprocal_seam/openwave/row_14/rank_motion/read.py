"""Compare an enrolled end transfer with an open homogeneous guide calculation."""

# ruff: noqa: E402
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path

for name in (
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "MKL_NUM_THREADS",
):
    os.environ[name] = "1"

import numpy as np
from .apparatus import HERE, check, contractions, finite, fibre
from .travel import two_arms
from . import curvature, tilt, band
from .certify import ratio, scaled

OUT = HERE / "readings.json"


def refresh(archive=None):
    data = check(archive)
    data["later_plan"] = sha256((HERE / "CHECKS.md").read_bytes()).hexdigest()
    data["timing"] = tilt.monitored_error()
    data["tilt"] = tilt.test()
    for p, k in enumerate(["N", "P"]):
        c, _, _, v = contractions(p)
        data[k] = dict(
            gradient_count=len(v),
            example_and_twice_flux=v[0],
            contact_x18=(c // 36**2).tolist(),
            gap_energy_x216=band.splitting(p),
        )
    assert np.array_equal(finite(0, 0, 0), finite(1, 0, -3))
    data["zero_electric_same"] = []
    data["guide"] = []
    data["aperture"] = []
    for width in [1, 2]:
        left, right = [fibre(p, 0, width) for p in [0, 1]]
        assert all(np.array_equal(a, b) for a, b in zip(left, right))
        data["zero_electric_same"].append(len(left[0]))
    for a in (2, 1):
        n, gn = two_arms(0, a)
        p, gp = two_arms(1, a)
        data["aperture"].append(
            dict(a2=a, N=n, P=p, frequency_ratio_x1e9=scaled(ratio(gp, gn), 9))
        )
        for width in [1, 2]:
            data["guide"].append(band.scan(a, width) | curvature.pair(a, width))
    return clean(data)


def clean(v):
    if isinstance(v, dict):
        return {k: clean(t) for k, t in v.items()}
    if isinstance(v, list):
        return [clean(t) for t in v]
    if isinstance(v, np.integer):
        return int(v)
    if isinstance(v, float):
        return float(f"{v:.10g}")
    return v


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    cli = argparse.ArgumentParser()
    cli.add_argument("--write", action="store_true")
    cli.add_argument("--archive", type=Path)
    args = cli.parse_args()
    r = refresh(args.archive)
    if args.write:
        with OUT.open("x") as f:
            f.write(json.dumps(r, indent=2) + "\n")
    else:
        assert r == json.loads(OUT.read_bytes())
    for z in r["aperture"]:
        print(z["a2"], z["frequency_ratio_x1e9"])
    for z in r["guide"]:
        print(z["a2"], z["width"], z["inertia_N_over_P_x1e7"])
    print(r["tilt"])
