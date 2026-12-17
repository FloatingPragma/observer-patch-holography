"""Compare angular and radial pulse readings on the same stationary gates.

These are detector controls in the current limit. The reader does not see
the mixing ratios. The deformed length profiles are independent controls.
"""

import argparse
import gzip
import hashlib
import json
from math import acos, atanh, cos, sin, sqrt

import numpy as np
from scipy.integrate import quad

from . import flight, inside_sky, sky_pulses
from .registration import HERE

FILE = HERE / "sky_shells.json.gz"
SETTINGS = (0.25, 0.5, sqrt(0.5), 0.85)
ANGLES = (0.16, 0.08, 0.04)
# Central self, shell self, both orders, neighbours in two planes.
PAIRS = [(0, 0), (1, 1), (0, 1), (1, 0)] + [(1, j) for j in range(2, 8)]


def rotations(indices):
    p = flight.spectrum()[list(indices)]
    j = p - p.conj()
    gram = np.einsum("aij,bji->ab", p, j).real
    u, a, b = np.einsum("ij,jkl->ikl", np.linalg.inv(np.linalg.cholesky(gram)), j)
    axes = np.array([u] + [cos(t) * u + sin(t) * w for w in (a, b) for t in ANGLES])
    pure = (axes @ axes + axes) / 2
    assert abs(pure @ pure - pure).max() < 1e-12
    return axes, [acos(np.trace(pure[0] @ x).real) for x in axes[1:]]


def generate():
    rows = []
    for bank, indices in enumerate(((3, 1, 4), (8, 5, 9))):
        j, angles = rotations(indices)
        weights, analyzer = sky_pulses.rays(bank, 32)
        for i, strength in enumerate(SETTINGS):
            mixed = (j @ j + strength * j) / 2
            assert np.linalg.eigvalsh(mixed).min() > -1e-12
            gain = np.einsum("aij,bji->ab", mixed, analyzer - analyzer.conj()).real
            f = 1 + np.vstack([np.zeros(len(weights)), gain])
            traces = sky_pulses.ordered(weights, f, PAIRS)
            rows.append(
                {
                    "pilot": indices[0],
                    "slot": i,
                    "angles": angles,
                    "trace": traces.round(11).tolist(),
                }
            )
    return {
        "time": sky_pulses.TIMES.tolist(),
        "width": sky_pulses.WIDTH,
        "pairs": PAIRS,
        "bearings": len(weights),
        "trials": rows,
    }


def deformation():
    # An independent radial line element with identical areal labels and lapse.
    outer = sqrt(0.5)
    a = -1 + outer**3 / (3 * (atanh(outer) - outer))

    def slope(x):
        return a * x * x + x**4

    def echo(x):
        return 2 * quad(lambda y: slope(y) / (1 - y * y), 0, x)[0]

    volume = quad(lambda y: slope(y) * y * y / sqrt(1 - y * y), 0, outer)[0]
    return {
        "quadratic": a,
        "outer_change": echo(outer),
        "inner_change": echo(0.5),
        "volume_per_solid_angle": volume,
    }


def read(raw):
    assert [tuple(p) for p in raw["pairs"]] == PAIRS
    rows = []
    for row in raw["trials"]:
        mass, u, d = inside_sky.moments(
            np.array(row["trace"]), np.array(raw["time"]), raw["width"]
        )
        q = sqrt(mass[0] / mass[1])
        theta = np.array(row["angles"]).reshape(2, 3)
        widths = q * d[4:].reshape(2, 3) / theta
        # Small-angle derivative by quadratic interpolation in angle squared.
        # No radial measurements, target areas or gate strengths enter it.
        estimate = [
            np.polynomial.polynomial.polyfit(t**2, w, 2)[0]
            for t, w in zip(theta, widths, strict=True)
        ]
        x = float(np.mean(estimate))
        t = float(d[2] + d[3])
        rows.append(
            {
                "pilot": row["pilot"],
                "slot": row["slot"],
                "rate": q,
                "forward": float(d[2] + u[2]),
                "back": float(d[3] + u[3]),
                "transverse": widths.tolist(),
                "radii": [float(z) for z in estimate],
                "area_fraction": x * x,
                "round_trip": t,
                "rate_residual": q * q + x * x - 1,
                "timing_residual": t - 2 * atanh(x),
            }
        )
    return {"bearings": raw["bearings"], "trials": rows, "control": deformation()}


def run():
    data = gzip.decompress(FILE.read_bytes())
    return {
        "unpacked_sha256": hashlib.sha256(data).hexdigest(),
        **read(json.loads(data)),
    }


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--produce", action="store_true")
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    if args.produce or args.verify:
        data = json.dumps(generate(), separators=(",", ":")).encode()
        if args.verify:
            assert gzip.decompress(FILE.read_bytes()) == data
        else:
            FILE.write_bytes(gzip.compress(data, mtime=0))
    print(json.dumps(run(), indent=2))
