"""What a signed launch comparison fixes about subsequent motion and charge."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from . import sweep as sw

b = sw.b
THETA = np.pi / 8
FLOOR = 0.14166
BARRIER = 0.151
PRICE = 0.14180
FIDELITY = (BARRIER - PRICE) / (BARRIER - FLOOR)


def certify(launch):
    g = launch.ground(7, 1)[0].ravel()
    g /= np.linalg.norm(g)
    for kind in sw.SETTINGS:
        h = sw.hamiltonian(launch, kind).toarray()
        if kind == "symmetric":
            h += (BARRIER - FLOOR) * np.outer(g, g)
        h[np.diag_indices(len(h))] -= BARRIER + 0.000005
        sw.positive(h)
    return g


def prices(launch, g, kick):
    x = (launch.x - b.CENTER).sum(axis=0).repeat(4)
    h = sw.hamiltonian(launch, "symmetric")

    def price(angle):
        z = g * np.exp(1j * (kick - angle) * x)
        return float(np.real(np.vdot(z, h @ z)))

    p, q, r = values = [price(beta) for beta in (0.0, np.pi / 2, np.pi)]
    a, c = (p + r) / 2, (p - r) / 2
    d = q - a
    assert np.isclose(
        np.angle(np.exp(1j * (np.arctan2(-d, -c) - kick))), 0.0, atol=1e-12
    )
    for beta in (THETA, -THETA):
        assert abs(price(beta) - a - c * np.cos(beta) - d * np.sin(beta)) < 1e-12
    return dict(settings=values, positive=price(THETA), negative=price(-THETA))


def lower(p):
    return max(0, np.sqrt(FIDELITY * p) - np.sqrt((1 - FIDELITY) * (1 - p))) ** 2


def upper(p):
    return 1 - lower(1 - p)


def evaluate(layers, launch, g):
    space = b.Space(*b.cone(launch.lo, launch.hi, layers * 12))
    assert (space.lo, space.hi) == (997, 1056)
    plans = b.layers_for(space, layers)
    phase = np.exp((-1j / b.DEN) * space.cost)
    y = space.x - b.CENTER
    near = abs(4 * y - y.sum(axis=0)) <= 4
    core = (near.sum(axis=0)[:, None] - 4 * near.T) / 3
    compact = (y[3] - y[0]) < 7
    moving = {}
    for direction in (-1, 1):
        moving[direction] = (
            compact[:, None]
            & (direction * y.T >= 2)
            & (direction * (y.sum(axis=0)[:, None] - y.T) >= 6)
        )
    v = np.zeros((space.size, 4, 2), complex)
    v[b.indices(launch.x - space.lo)] = g.reshape(-1, 4, 1) * np.exp(
        1j
        * THETA
        * (launch.x - b.CENTER).sum(axis=0)[:, None, None]
        * np.array([1, -1])
    )
    lo, hi = launch.lo, launch.hi

    def observe(mask):
        return (p * mask[:, :, None]).sum(axis=(0, 1))

    results = []
    for t in range(85):
        if t:
            m = (t - 1) % 7
            lo, hi = b.cone(lo, hi, [layers[m]])
            sw.joint.apply(v, space, plans[m], phase, 1, lo, hi)
        # All nonzero position sets inside the two extremal fronts.
        p = abs(v) ** 2
        core_mean = observe(core)
        subset = observe(moving[1])
        back = observe(moving[-1])
        results.append(
            [
                p[compact].sum(axis=(0, 1)),
                core_mean,
                [subset[0], back[1]],
                [back[0], subset[1]],
            ]
        )
    return np.array(results)


def first_at(table, bounds):
    # The last matching can leave a detector unchanged. Give its first
    # occurrence within numerical resolution, without rounding the bounds.
    return (abs(table - bounds) <= 1e-12).argmax(axis=0).tolist()


def run():
    sw.gates()
    data, _, layers, _ = b.setup()
    raw = Path(__file__).with_name("bound.json").read_bytes()
    doc = json.loads(raw)
    assert (
        doc["guide_sha256"] == b.GUIDE_SHA
        and doc["manifest_sha256"] == data["manifest_sha256"]
    )
    series = doc["trials"][1]["studies"]["1"]["series"]
    launch = b.Space(1019, 1031)
    g = certify(launch)
    values = [prices(launch, g, k) for k in (THETA, -THETA, 0.0, np.pi)]
    table = evaluate(layers, launch, g)
    for ref, top in zip(series, table[::7], strict=True):
        for key, i in (("all_seven", 0), ("charge_1", 1)):
            np.testing.assert_allclose(top[i], ref[key][1:3], atol=1e-11, rtol=0)
        for j, sign in enumerate([1, -1]):
            for i, d in enumerate([sign, -sign], 2):
                assert abs(top[i, j] - ref[f"compact_{d}"][j + 1]) < 1e-11
    limits = dict(
        compact=float(lower(0.707)),
        charge=float(2 * upper((1 - 0.317) / 2) - 1),
        initial=float(upper(0.031)),
        forward=float(lower(0.575)),
        opposite=float(upper(0.0065)),
    )
    assert table[:, 0].min() > 0.70701 and table[:, 1].max() < -0.31701
    assert (
        table[0, 2:].max() < 0.03099
        and table[-1, 2].min() > 0.57501
        and table[-1, 3].max() < 0.00649
    )
    return dict(
        manifest_sha256=doc["manifest_sha256"],
        guide_sha256=b.GUIDE_SHA,
        source=sha256(raw).hexdigest(),
        price_limit=PRICE,
        fidelity=FIDELITY,
        limits=limits,
        comparisons=values,
        minima=table.min(axis=0).tolist(),
        maxima=table.max(axis=0).tolist(),
        first_min=first_at(table, table.min(axis=0)),
        first_max=first_at(table, table.max(axis=0)),
        release=table[0].tolist(),
        end=table[-1].tolist(),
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
