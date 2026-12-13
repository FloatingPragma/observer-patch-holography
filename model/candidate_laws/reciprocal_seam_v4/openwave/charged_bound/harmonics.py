"""Can conserved sweep comparisons alone force compactness?"""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import bound as b
from . import joint
from . import sweep as s


WIDTH = 32
STOPS = 12
HOME = (250, 750, 1250, 1750)
SLOPES = (-1, -3, 3, 1)
CHOICES = (
    0,
    8,
    32,
    40,
    48,
    56,
    64,
    72,
    80,
    96,
    112,
    120,
    128,
    136,
    144,
    160,
    168,
    176,
    184,
    192,
    208,
    216,
    224,
    232,
    240,
)


def reference(layers, n):
    launch = b.Space(1019, 1031)
    space = b.Space(*b.cone(launch.lo, launch.hi, layers * n))
    ix = b.indices(launch.x - space.lo)
    w = np.zeros((space.size, 4, 1), complex)
    assert space.cost.max() <= 536
    phases = np.exp((-1j / b.DEN) * space.cost)
    plans = b.layers_for(space, layers)
    w[ix, :, 0] = (
        launch.ground(7, 1)[0]
        * np.exp(1j * np.pi / 8 * (launch.x - b.CENTER).sum(axis=0))[:, None]
    )
    start = w[ix].copy()
    moments = [1.0]
    compact = []
    lo, hi = launch.lo, launch.hi
    price = float(
        np.real(
            np.vdot(start.ravel(), s.hamiltonian(launch, "symmetric") @ start.ravel())
        )
    )
    for _ in range(n):
        for layer, plan in zip(layers, plans, strict=True):
            lo, hi = b.cone(lo, hi, [layer])
            joint.apply(w, space, plan, phases, 1, lo, hi)
        moments.append(np.vdot(start, w[ix]))
        compact.append(float((abs(w[space.x[3] - space.x[0] < 7]) ** 2).sum()))
    return np.array(moments), compact, price


def single(layers, start, slope, n):
    v = np.zeros(2049, complex)
    v[start] = 1
    phase = np.exp((-1j * slope / 108) * np.arange(len(v)))
    gate = b.turn(slope / 108)
    moments = [1.0]
    for _ in range(n):
        for layer in layers:
            idx = np.array(layer)
            v[idx], v[idx + 1] = gate @ np.stack((v[idx], v[idx + 1]))
            v *= phase
        moments.append(v[start])
    return np.array(moments)


def build(layers, n):
    return np.prod(
        [single(layers, i, k, n) for i, k in zip(HOME, SLOPES, strict=True)], axis=0
    )


def pulse():
    t = np.arange(-WIDTH, WIDTH + 1)
    taper = np.cos(t * np.pi / (2 * WIDTH + 2))[:, None]
    return taper * np.exp(2j * np.pi / 256 * t[:, None] * CHOICES)


def score(moments):
    t = np.arange(-WIDTH, WIDTH + 1)
    vec = pulse()
    assert abs(vec).sum(axis=0).max() < 45
    p = []
    for j in range(STOPS + 2):
        diff = j + t[None, :] - t[:, None]
        gram = np.where(diff < 0, moments[abs(diff)].conj(), moments[abs(diff)])
        p.append((vec.conj() * (gram @ vec)).sum(axis=0))
    assert min(np.real(p[0])) > 26 and np.max(abs(np.imag(p[0]))) < 1e-11
    return np.array(p) / p[0]


def coordinates(a):
    return np.concatenate((a[: STOPS + 1].real, a[1 : STOPS + 1].imag))


def run():
    s.gates()
    old = s.iv.dps
    try:
        s.iv.dps = 35
        for slope, end in [(j, 2049) for j in SLOPES] + [(1, 537)]:
            z = np.exp((-1j * slope / 108) * np.arange(end))
            for j, u in enumerate(z):
                assert (
                    abs(
                        s.iv.exp(-s.iv.j * slope * j / 108)
                        - s.iv.mpc(float(u.real), float(u.imag))
                    )
                    < 1e-13
                )
    finally:
        s.iv.dps = old
    data, _, layers, _ = b.setup()
    raw = Path(__file__).with_name("bound.json").read_bytes()
    bound = json.loads(raw)
    assert (
        bound["guide_sha256"] == b.GUIDE_SHA
        and bound["manifest_sha256"] == data["manifest_sha256"]
    )
    measurements = bound["trials"][1]["studies"]["1"]["series"]
    target, compact, price = reference(layers, STOPS + 1)
    assert price < 0.17805
    for row, p in zip(measurements[1:], compact[:-1], strict=True):
        assert abs(row["all_seven"][1] - p) < 1e-11
    n = 2 * WIDTH + STOPS + 1
    ahead = [b.cone(i, i, layers * n) for i in HOME]
    regions = []
    for i in HOME:
        c = b.cone(i, i, layers * (WIDTH + STOPS + 1))
        d = b.cone(i, i, layers[::-1] * WIDTH)
        regions.append([min(c[0], d[0]), max(c[1], d[1])])

    def gaps(r):
        return [q[0] - p[1] for p, q in zip(r, r[1:])]

    assert min(gaps(ahead)) > 1 and min(gaps(regions)) > 300
    orbit = build(layers, n)
    assert abs(orbit[1:]).sum() < 0.1
    values = score(orbit)
    a = coordinates(values)
    h = coordinates(target)
    inverse = np.linalg.inv(a)
    assert np.max(np.sum(abs(inverse), axis=1)) < 6
    assert np.max(np.sum(abs(inverse @ a - np.eye(len(a))), axis=1)) < 1e-11
    weights = np.linalg.solve(a, h)
    matched = values @ weights
    assert (
        min(weights) > 0.0004
        and max(abs(matched[: STOPS + 1] - target[: STOPS + 1])) < 1e-12
    )
    assert matched[-1].real - target[-1].real > 0.047

    def pairs(z):
        return np.column_stack((z.real, z.imag)).tolist()

    return dict(
        manifest_sha256=data["manifest_sha256"],
        guide_sha256=b.GUIDE_SHA,
        source=sha256(raw).hexdigest(),
        seed=list(HOME),
        holders=[data["source_offsets"][i] for i in HOME],
        max_lag=n,
        check_cones=[list(c) for c in ahead],
        outcome_cones=regions,
        spectral_columns=list(CHOICES),
        weights=weights.tolist(),
        compact=compact,
        launch_price=price,
        active=pairs(target),
        separated=pairs(matched),
        sharp=pairs(orbit[: STOPS + 2]),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("checks required")
    result = run()
    path = Path(__file__).with_suffix(".json")
    if args.write:
        path.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")
    b.check(result, json.loads(path.read_bytes()))
    print("Verified", path)
