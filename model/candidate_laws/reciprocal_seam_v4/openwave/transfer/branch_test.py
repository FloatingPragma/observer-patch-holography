"""Check alias rejection and replay the physical order before terminal alignment."""

import json
from math import pi
from pathlib import Path

import numpy as np

from ...runner import check
from . import branch


def test_response():
    data = branch.read()
    check(data, json.loads(Path(branch.__file__).with_suffix(".json").read_bytes()))
    for r in data["fixed_mixtures"] + data["translating"]:
        u, h = (
            branch.inertia.study.phases(3, branch.inertia.parameter(3, r["k"], high))[2]
            for high in (False, True)
        )
        t = complex(*r["first"])
        assert abs(complex(*r["second"]) - t**2 + (t - u) * (t - h)) < 1e-12
        assert r["reference"] > 0.0017
        if r["mixed"]:
            assert r["one_line_residual"] > 0.013
        else:
            assert abs(t - u) < 1e-12
            assert (
                abs(r["moving_per_sweep"] - branch.line(r["k"], False) + r["k"] / 2)
                < 1e-12
            )
    left, center, right = [a["moving_per_sweep"] for a in data["translating"]]
    assert min(left - center, right - center) > 0.003
    assert abs(branch.speed(branch.K0) - 0.5) < 1e-14
    h = 1e-5
    assert (
        abs(
            (branch.speed(branch.K0 + h) - branch.speed(branch.K0 - h)) / (2 * h)
            - data["curvature"]
        )
        < 1e-9
    )
    assert (1 - 0.765**32) ** 2 > 0.9996
    for row in data["packet"]:
        assert abs(branch.speed(row["k"]) - row["velocity"]) < 1e-12
        assert row["tail_ratio"] < 0.765 and row["k"] < pi / 2


def test_raw_order():
    # Packed ranks of three occupied sites, including the whole reachable cone.
    chart = branch.inertia.apparatus(False)
    data = json.loads(Path(branch.__file__).with_suffix(".json").read_bytes())
    prefix, parity = branch.inertia.align(chart["priority"])
    assert parity == 0
    lo, n = 198, 68
    a, b = branch.OFFSET, branch.OFFSET + branch.WIDTH - 1
    for layer in prefix[::-1] + chart["layers"] * 4 + prefix:
        a -= int(a - 1 in layer)
        b += int(b in layer)
    assert lo < a <= b < lo + n - 1

    def rank(x, y, z):
        return x + y * (y - 1) // 2 + z * (z - 1) * (z - 2) // 6

    x, y, z = np.transpose(
        [(i, j, k) for k in range(2, n) for j in range(1, k) for i in range(j)]
    )
    np.testing.assert_array_equal(rank(x, y, z), np.arange(len(x)))
    moves = [
        (x, y > x + 1, np.ones_like(x)),
        (y, z > y + 1, y),
        (z, z < n - 1, z * (z - 1) // 2),
    ]

    def apply(v, layers, sign=1):
        for layer in layers:
            live = np.zeros(len(chart["sites"]), bool)
            live[layer] = True
            for pos, mask, shift in moves:
                i = np.flatnonzero(mask & live[lo + pos])
                j = i + shift[i]
                d = (0.5 + sign * 0.5j) * (v[i] - v[j])
                v[i] -= d
                v[j] += d

    trials = data["translating"] + data["fixed_mixtures"]
    v = np.zeros((len(x), len(trials) + 1), complex)
    incoming = rank(*(np.array(branch.WORDS).T + branch.OFFSET - lo))
    v[incoming, 0] = 1 / np.sqrt(len(incoming))
    for j, r in enumerate(trials, 1):
        v[incoming, j] = branch.launch(r["k"], r["mixed"])
    apply(v, prefix[::-1], -1)
    last = 0
    for row, (count, site) in enumerate(data["counts_and_first_sites"]):
        apply(v, chart["layers"] * ((count - last) // 7))
        last = count
        out = v.copy()
        apply(out, prefix)
        p = site - lo
        replies = out[rank(p, p + 1, p + 2)]
        for j, r in enumerate(trials, 1):
            actual = abs(replies[0] + branch.PHASES * replies[j]) ** 2 / r["weights"]
            np.testing.assert_allclose(
                actual, r["probabilities"][row], rtol=0, atol=1e-13
            )
