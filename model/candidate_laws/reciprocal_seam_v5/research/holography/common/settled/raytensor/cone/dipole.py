"""Rest dipole from one raw signal-pilot score paired with H's signed activation."""

import argparse
import json
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
from math import pi, sqrt

import numpy as np

from .. import experiment, panel, uniform
from ..matter import pairing
from . import bit

ROOT = bit.ROOT
SEED = 202612171539
N = 2**38
TAIL = 31
V = np.array([7.0, 7.0, -7.0]) / 16
R = np.linalg.norm(V)
S = sqrt(1 - R * R)
K = 4 / (21 * pi)
SIGNS = (1, -1)
CASES = ("sharp", "reverse", "shared", "independent", "shuffle")
MANIFEST = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
PINS = {
    "bit.json": "61bbaab96cd733ab814382e786dc9e0a1a843fc70bd906fe961d500d67e77f9c",
    "../receipt.json": "3cae047a86aec43f59b5aa08b6569e6b0d7dee2cfd989fed06877f9d3bf3121a",
}


def pinned(name):
    raw = (ROOT / name).read_bytes()
    assert sha256(raw).hexdigest() == PINS[name]
    data = json.loads(raw)
    assert data["manifest"] == MANIFEST
    return data


def axial(frames):
    c = np.array([1, -1, 1, -1, -1, 1]) * 7 / 60
    f = frames[1:7]
    d = np.array([float(F(a["gain"])) for a in f])
    n = np.array([a["trials_per_cell"] for a in f])
    w = c / (n * d**2)
    return [
        w @ np.array([a["unsigned_pairs"] for a in f]),
        sqrt(60 * sum(w * w * n * np.minimum(1, 2 * d) ** 2)) + 20 * max(abs(w)),
    ]


def joint(a, h, mu, sense, old=False):
    """Sum over both scores and the independent reference. Choose a score fairly."""
    p = np.zeros((2, 3))
    for l, t, z, i in product(SIGNS, SIGNS, SIGNS, (0, 1)):
        mass = (1 + (l + t) * a + l * t * h) * (1 + z * mu) / 16
        active = 0.5 + sense * (z - l * t) / 4
        sign = z if old else (l, t)[i]
        p[(sign + 1) // 2] += mass * np.array([active / 2, active / 2, 1 - active])
    assert p.min() >= 0 and abs(p.sum() - 1) < 1e-13
    return p


def gates(v, w):
    for y in np.vstack([0.8 * np.eye(3), V]):
        for b in SIGNS:
            g = uniform.gate(b * y, v)
            ideal = (
                3 * (1 + b * v @ y) ** 2 + (1 - y @ y) * (1 - (v * v).sum(axis=1))
            ) / 16
            np.testing.assert_allclose(g, ideal, atol=2e-13, rtol=0)
            q = w * g / float(uniform.P)
            np.testing.assert_allclose(
                np.r_[q.sum(), q @ v], np.r_[1, 2 * b * y / 7], atol=2e-13, rtol=0
            )
            yield q


def infer(marks, mu, err, gmin):
    # setting, bearing, sense, retained sign (-,+), H (D,B,blank)
    signed = (marks[:, :, :, 1] - marks[:, :, :, 0]) / N
    b = np.array(SIGNS)
    c = np.mean((signed @ [1, 1, -1]) * np.outer(b, b), axis=(1, 2))
    u = np.mean(signed.sum(axis=-1) * b[:, None], axis=(1, 2))
    width = sqrt(2 * TAIL / (4 * N)) + 1e-12
    scale = np.array([0.8, 0.8, 0.8, 1.0])
    point = 21 * c / (mu - 1) / scale
    error = (21 * width / scale + abs(point) * err) / (1 - mu - err)
    simple = 21 * u / 2 / scale
    z = np.array([V @ point[:3], abs(V) @ error[:3]])
    # Treat the programmed slope as unknown, bounded by independent BIT records.
    lo, hi = z[0] - z[1], z[0] + z[1]
    free = np.array([min(lo, lo / (4 * gmin)), max(hi, hi / (4 * gmin))])
    return {
        "program_bound": [gmin, 0.25],
        "projected_unknown_slope": free.tolist(),
        "expansion_unknown_slope": (2 * K * S * free).tolist(),
        "opposite_unknown_slope": (K * R * free).tolist(),
        "calibration": [mu, err],
        "coupled": np.stack([point, error], axis=1).tolist(),
        "sign_only": np.stack([simple, 21 * width / 2 / scale], axis=1).tolist(),
        "projected": z.tolist(),
        "expansion": (2 * K * S * z).tolist(),
        "opposite": (K * R * z).tolist(),
    }


def clock(r, omega, m, D, correction=True):
    """Scalar representative at u=0. Keep proper area fixed and normalize emitter."""
    delta = np.trace(D) - 1
    q = r * r * (1 + 2 * m @ omega + omega @ D @ omega)
    duq = 2 * r * (1 + m @ omega)
    phi = -K * (q - delta / 7) / 4
    du_phi = r * phi - K * duq / 4
    central = K * delta / 28 if correction else 0
    return (phi - r * du_phi - (1 - r * r) * central) / (r * r)


def run():
    old = pinned("bit.json")
    earlier = pinned("../receipt.json")
    manifest = ROOT / "../../../../../../cloud/receipts/level202-r13952/manifest.json"
    assert sha256(manifest.read_bytes()).hexdigest() == MANIFEST
    uniform.hardware()
    assert panel.sky.registration()["manifest"] == MANIFEST
    cols = pairing.signals(panel.settings()[0])
    assert np.all(cols[:, 0] == 1)
    u = np.array(cols[0, 1:], float)
    np.testing.assert_allclose(u, [0.6, 0.8, 0])
    assert np.array_equal(cols[0, 1:], -cols[1, 1:])
    v, w, _ = panel.design()
    assert np.array_equal(v[55], V)
    rows = list(gates(v, w))
    rng = np.random.default_rng(SEED)
    results = {}
    for case in CASES:
        single = v @ u / 3
        m = {"reverse": -1, "shared": 0, "independent": 0}.get(case, 1)
        pair = single**2 * int(case != "independent")
        mu = w @ pair
        counts = []
        losses = []
        for row in rows:
            q = w if case == "shuffle" else row
            for sense in SIGNS:
                a, h = m * (q @ single), q @ pair
                p = joint(a, h, mu, sense)
                np.testing.assert_allclose(
                    (p[1] - p[0]) @ [1, 1, -1], sense * (mu - 1) * a / 2, atol=1e-14
                )
                losses.append(int(rng.negative_binomial(N, float(uniform.P))))
                counts.append(rng.multinomial(N, np.round(p.ravel(), 14)))
        marks = np.array(counts).reshape(4, 2, 2, 2, 3)
        source = "mixture" if case == "independent" else "ray"
        estimate, _, e, _ = bit.moments(old[source][0])
        results[case] = dict(
            rejected=np.array(losses).reshape(4, 2, 2).tolist(),
            marks=marks.tolist(),
            **infer(marks, estimate, e, bit.activation_bound(old[source][0])[0]),
        )
    return {
        "manifest": MANIFEST,
        "inputs": PINS,
        "seed": SEED,
        "admissions_per_bank": N,
        "cases": results,
        "unsigned": {
            name: axial(earlier[name]["frames"]) for name in ("ray", "mixture")
        },
    }


if __name__ == "__main__":
    opts = argparse.ArgumentParser()
    opts.add_argument("--write", action="store_true")
    args = opts.parse_args()
    path = ROOT / "dipole.json"
    data = run()
    if args.write:
        path.write_text(json.dumps(data, indent=2) + "\n")
    else:
        experiment.replay(data, json.loads(path.read_text()))
    print(data["unsigned"])
    for name, item in data["cases"].items():
        print(
            name,
            item["projected"],
            item["coupled"][3],
            item["expansion"],
            item["opposite"],
        )
