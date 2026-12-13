"""A private three-share response with joint compactness, centre and transport tests."""

import argparse
import json
from hashlib import sha256
from itertools import product
from pathlib import Path

import numpy as np

from . import phase as ph

b = ph.b
HERE = Path(__file__).parent
TRIPLES = list(product(range(3), repeat=3))


def code():
    # One common positive-name factor on every position word and lower rank.
    return np.eye(3)[[sum(u) % 3 for u in TRIPLES]] / 3


def checks():
    v = code()
    omega = np.exp(2j * np.pi / 3)
    f = omega ** np.outer(np.arange(3), np.arange(3)) / np.sqrt(3)
    read = np.kron(np.kron(f, f), f).conj().T
    np.testing.assert_allclose(v.T @ v, np.eye(3), atol=1e-14)
    sharp = np.stack(
        [abs(v[np.array(TRIPLES).sum(axis=1) % 3 == k]) ** 2 for k in range(3)]
    ).sum(axis=1)
    np.testing.assert_allclose(sharp, np.eye(3), atol=1e-14)
    assert np.allclose(read @ v @ f, np.eye(27)[:, [0, 13, 26]])
    marked = abs(read @ v) ** 2 @ abs(f) ** 2
    np.testing.assert_allclose(marked[[0, 13, 26]], np.ones((3, 3)) / 3, atol=1e-14)
    # Every pair, with the third traced out. Integer numerator over nine.
    nums = []
    for rank in range(3):
        for k in range(3):
            x = (3 * v[:, k]).astype(int).reshape(3, 3, 3)
            y = np.moveaxis(x, rank, 0).reshape(3, 9)
            nums.append(y.T @ y)
    assert all(np.array_equal(n, nums[0]) for n in nums)
    return dict(
        two_report_numerator=nums[0].tolist(),
        marked_fourier=marked[[0, 13, 26]].tolist(),
    )


def gates(y):
    # Rows of y are the four sorted holder indices relative to 1025.
    negative = (abs(4 * y - y.sum(axis=0)) <= 4).T
    assert not negative[:, [0, 3]].any()
    ahead = np.zeros((*negative.shape, 2), bool)
    exterior = np.zeros_like(ahead)
    for j, d in enumerate((1, -1)):
        ahead[:, :, j] = (
            negative & (d * y.T >= 2) & (d * (y.sum(axis=0)[:, None] - y.T) >= 6)
        )
        exterior[:, :, j] = negative & (np.max(d * y, axis=0)[:, None] > 6)
    assert not (exterior & ~ahead).any()
    return negative[:, :, None], ahead, exterior


def flight(layers):
    source = b.Space(1019, 1031)
    g = source.ground(7, 1)[0]
    space = b.Space(*b.cone(source.lo, source.hi, layers * 12))
    assert (space.lo, space.hi) == (997, 1056)
    plans = b.layers_for(space, layers)
    phase = np.exp(-1j / b.DEN * space.cost)
    compact = space.x[3] - space.x[0] < 7
    masks = gates(space.x[:, compact] - b.CENTER)
    v = np.zeros((space.size, 4, 2), complex)
    ix = b.indices(source.x - space.lo)
    start = g[:, :, None] * np.exp(
        1j
        * ph.THETA
        * (source.x - b.CENTER).sum(axis=0)[:, None, None]
        * np.array([1, -1])
    )
    v[ix] = start
    lo, hi = source.lo, source.hi
    moments = []
    rows = []
    for t in range(85):
        if t:
            j = (t - 1) % 7
            lo, hi = b.cone(lo, hi, [layers[j]])
            ph.sw.joint.apply(v, space, plans[j], phase, 1, lo, hi)
        if t % 7 == 0:
            moments.append((np.conj(start) * v[ix]).sum(axis=(0, 1)))
        p = abs(v[compact]) ** 2
        rows.append([p.sum(axis=(0, 1)), *[(p * q).sum(axis=(0, 1)) for q in masks]])
    return np.array(rows), np.array(moments), (abs(start) ** 4).sum(axis=(0, 1))


def run():
    data, _, layers, _ = b.setup()
    phase, delay = [
        (HERE / name).read_bytes() for name in ("phase.json", "harmonics.json")
    ]
    ref, control = json.loads(phase), json.loads(delay)
    for r in (ref, control):
        assert (
            r["manifest_sha256"] == data["manifest_sha256"]
            and r["guide_sha256"] == b.GUIDE_SHA
        )
    names = checks()
    rows, moments, marked = flight(layers)
    assert ref["fidelity"] == ph.FIDELITY and ref["price_limit"] == ph.PRICE
    np.testing.assert_allclose(
        rows[:, 0].min(axis=0), ref["minima"][0], rtol=0, atol=1e-11
    )
    for key in ("active", "separated"):
        z = np.array(control[key][:13])
        np.testing.assert_allclose(
            moments[:, 0], z[:, 0] + 1j * z[:, 1], rtol=0, atol=1e-10
        )
    cones = control["outcome_cones"]
    assert min(b[0] - a[1] for a, b in zip(cones, cones[1:])) >= 316
    floors = np.array([0.707, 0.499, 0.453, 0.099])
    tested = np.array([*rows[:, :2].min(axis=(0, 2)), *rows[-1, 2:].min(axis=1)])
    assert (tested > floors + 0.00001).all()
    assert rows[0, 2].max() < 0.028 and rows[0, 3].max() == 0
    limits = np.array([[ph.lower(q), ph.lower(2 * q / 3)] for q in floors])
    overlap = abs(moments[1])
    assert overlap.max() < 0.81
    age = (1 - overlap**2) / 2
    return dict(
        manifest_sha256=data["manifest_sha256"],
        guide_sha256=b.GUIDE_SHA,
        phase_sha256=sha256(phase).hexdigest(),
        separated_sha256=sha256(delay).hexdigest(),
        **names,
        tested=tested.tolist(),
        rounded=floors.tolist(),
        retained_missing=limits.tolist(),
        launch_forward_ceiling=float(ph.upper(0.028)),
        odd_sum_floor=2 / (57 * 58),
        one_sweep=[[float(x.real), float(x.imag)] for x in moments[1]],
        age=age.tolist(),
        marked_equal_age=((1 - marked) / 2).tolist(),
        minima=rows.min(axis=0).tolist(),
        first_min=rows.argmin(axis=0).tolist(),
        columns=["compact", "negative", "forward_negative", "exterior_negative"],
        direction=[1, -1],
        series=rows.tolist(),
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
