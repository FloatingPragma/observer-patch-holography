"""A prepared family saturating the angular and aperture powers of the signed bound.

All coefficients are calculated from the regular continuation. No fit to
a bulk position or to the spare detector. Sharp disjoint writes have the
law measured in sky_signal_writes.json. This is not an archived abundance.
"""

import itertools
import json
from fractions import Fraction
from math import ceil, pi, sqrt

import numpy as np

from . import sky_signal as s

RAW = s.HERE / "sky_signal_writes.json"
UNIT = s.NORM * s.V0 / (8 * pi)


def moment(row):
    p = {int(d): Fraction(w) for d, w in row.items()}
    assert sum(p.values()) == 1
    mu = sum(k * w for k, w in p.items())
    return float(mu), float(sum(w * (k - mu) ** 2 for k, w in p.items()))


def filter_row(n, a, detectors):
    """Return response per unit charge for each seam. Only axial translations vary."""
    r = n * n
    size = 64 * r + 16
    m = min(size // 2, ceil(16 * size / (2 * pi * r)))
    w = (2 * pi / size) * np.arange(-m, min(m + 1, size // 2))
    x, y = w[:, None], w[None, :]
    scale = 24 * r * r
    v = (np.sin(x / 2) ** 2 + np.sin(y / 2) ** 2 + np.sin((x - y) / 2) ** 2) / 9
    heat = np.exp(scale * np.log1p(-v)) / size**2

    def mode(edge):
        i, j = edge[0]
        p, q = s.sub(*edge)
        return -np.exp(1j * (x * i + y * j)) * np.expm1(-1j * (x * p + y * q))

    base = s.NORM * r**3.5 * heat * mode(a)
    selector = np.exp(1j * np.arange(2 * n)[:, None] * w)
    return {
        name: (selector @ (base * mode(b).conj()).sum(axis=0)).real
        for name, b in detectors.items()
    }


def compare(weights, mu, var):
    return {"mean": float(weights @ mu), "write_sd": float(np.sqrt(weights**2 @ var))}


def setup(placement, home, central):
    n = placement["N"]
    r = n * n

    def oriented(pair):
        left, right = (set(map(tuple, v)) for v in pair)
        overlap = left & right
        assert len(overlap) == 2
        x, y = sorted(overlap)
        k = s.RAYS.index(s.sub(y, x))
        return (x, y) if s.add(x, s.RAYS[k - 1]) in left else (y, x)

    a = [oriented(p) for p in placement["train"]]
    b, spare = map(oriented, placement["receivers"])
    assert len(a) == 2 * n and a[0] == home and b == central
    assert all(s.sub(*e) == (0, -1) for e in a)
    assert all(i[1] == j[0] for i, j in itertools.pairwise(a))
    assert s.sub(*spare) == (0, -1) and s.sub(spare[0], a[0][0]) == (0, 2 * r)
    return b, spare


def panel(placement, case, law):
    n = placement["N"]
    a, b, side = s.chart(case)
    near, spare = setup(placement, a, b)
    local = side[1358954730, 1358954731][::-1]
    assert s.sub(*local) == s.sub(*a)
    z = filter_row(n, a, {"near": near, "spare": spare, "parallel": local})
    contrasts = {}
    sky = {}
    u = (2 * np.arange(n) + 1) / n - 1
    # Equal solid angle cells. Map the positive local axis to
    # the normalized transverse projection of a common polar direction.
    comp = np.sqrt(1 - u * u)
    gain = 1 / (2 * pi * n)
    for name, states in {
        "aligned": ["positive"] * 2,
        "reversed": ["negative"] * 2,
        "alternating": ["positive", "negative"],
        "blank": ["blank"] * 2,
    }.items():
        mu, var = np.array([law[e] for e in states] * n).T
        contrasts[name] = {k: compare(t, mu, var) for k, t in z.items()}
        # Two trials on disjoint seams per bearing. Independent patches.
        cell = compare(z["parallel"][:2], mu[:2], var[:2])
        sky[name] = {
            "z_field": float(gain * n * sum(comp) * cell["mean"]),
            "write_sd": float(gain * sqrt(n * (comp @ comp)) * cell["write_sd"]),
            "mean_total_squared_parallel": float(
                n * n * (cell["mean"] ** 2 + cell["write_sd"] ** 2)
            ),
        }
    return {
        "N": n,
        "R": n * n,
        "source_span_mesh": 2 * n,
        "near_spare_steps": 2 * n * n,
        "one_patch": contrasts,
        "equal_area_copies": sky,
    }


def make():
    data = json.loads(RAW.read_bytes())
    assert s.digest(s.cf.MANIFEST) == data["manifest_sha256"]
    assert s.digest(s.cf.SOURCE) == data["source_sha256"]
    case = json.loads(s.cf.SOURCE.read_bytes())["cases"][1]
    law = {k: moment(p) for k, p in data["flux_change_thirds"].items()}
    assert law == {
        "positive": (1.5, 2.25),
        "negative": (-1.5, 2.25),
        "blank": (0.0, 0.0),
    }
    return {
        "run": data["run"],
        "manifest_sha256": data["manifest_sha256"],
        "input_sha256": s.digest(RAW),
        "scope": "Independent prepared strict writes on fully enrolled continuations. Angular basis and delay matching supplied.",
        "limiting_aligned_means": {
            "near": 3 * UNIT / 2,
            "spare": -3 * UNIT / np.e,
            "parallel": 3 * UNIT,
            "equal_area_z": 3 * UNIT / 8,
        },
        "panels": [panel(p, case, law) for p in data["prepared_extension"]],
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
