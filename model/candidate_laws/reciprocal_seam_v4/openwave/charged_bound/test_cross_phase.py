"""Rebuild signed returns from explicit prefix reports and scalar local evolution."""

import cmath
from collections import defaultdict
from itertools import permutations, product
import json
from math import cos, hypot, sin
from pathlib import Path

import numpy as np
import pytest

from . import cross_phase as c

LAUNCH = ((1023, 1), (1024, -3), (1027, 1), (1028, 1))


def action(ket, active, pars):
    g, s, w = pars
    dest = defaultdict(complex)
    for word, a in ket.items():
        positions = dict(word)
        rows = [(positions, 1)]
        prefix = 0
        for j in range(word[0][0] - 1, word[-1][0] + 1):
            left = positions.get(j, 0)
            right = positions.get(j + 1, 0)
            old, new = prefix + left, prefix + right
            prefix = old
            if j not in active or left == right:
                extra = 2 * g + w if j in active and left == right == 1 else 0
                a *= cmath.exp(-1j * (old**2 * s / 9 + extra))
                continue
            half = (old**2 - new**2) * s / 18
            angle = hypot(g, half)
            common = cmath.exp(-1j * (g + (old**2 + new**2) * s / 18))
            r = sin(angle) / angle
            expanded = []
            for d, z in rows:
                expanded.append((d, z * common * (cos(angle) - 1j * half * r)))
                expanded.append(({**d, j: right, j + 1: left}, z * common * 1j * g * r))
            rows = expanded
        # The active links have symmetric matrices, even for unequal prices.
        for d, z in rows:
            out = tuple(sorted((j, q) for j, q in d.items() if q))
            dest[out] += a * z
    return dest


def direct(layers, pars):
    current = {LAUNCH: 1}
    for layer in layers:
        current = action(current, layer, pars)
    rows = [{} for _ in range(4)]
    for word, z in current.items():
        d = dict(word)
        rows[2 * (1022 in d) + (1029 in d)][word] = z
    for layer in layers:
        rows = [action(row, layer, pars) for row in rows]
    a = sum(row.get(LAUNCH, 0) for row in rows)
    # Propagate the terminal row by right multiplication (transposed action)
    # through the last fourteen visits in reverse order.
    bra = {LAUNCH: 1}
    for layer in reversed(layers * 2):
        bra = action(bra, layer, pars)
    return np.array(
        [a, *[sum(bra.get(word, 0) * v for word, v in row.items()) for row in rows]]
    )


@pytest.mark.parametrize("case", ["registered", "additive_contact"])
def test_scalar(case):
    doc = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())
    r = doc["signals"][case]
    _, _, layers, _ = c.b.setup()
    basis = [set(layer) for layer in layers]
    params = np.array([np.pi / 4, 1 / 12, -np.pi / 2 if case == "registered" else 0])
    forecast = c.instrument(layers)
    offsets = [params + sign * d for d in c.H * np.eye(3) for sign in (-1, 1)]
    sampled = []
    for p in (params, params + c.ERROR * [1, -1, 1], *offsets):
        a = direct(basis, p)
        sampled.append(a)
        np.testing.assert_allclose(forecast(p), a, atol=2e-13, rtol=0)
        assert abs(abs(a[0]) ** 2 - r["p14"]) < r["p14_error"]
        assert abs(np.conj(a[1]) * a[4] - complex(*r["F28"])) < r["F28_error"]

    # Independently check that all nine reported amplitude bounds round
    # outwards and retain the same grid point under 1e-9 slope noise.
    d = (np.array(sampled[3::2]) - sampled[2::2])[:, [0, 1, 4]] / (2 * c.H)
    norm = np.outer([8, 15, 1], [14, 28, 28])
    raw = abs(d) + c.H**2 * norm**3 / 6
    upper = np.array(r["slope_bounds"])
    assert np.all(upper >= raw + 1e-9)
    assert np.all(upper < raw - 1e-9 + 1e-7)
    for noise in (-1e-9, 1e-9):
        np.testing.assert_array_equal(c.slope_bounds(abs(d) + noise, norm), upper)

    extra = np.array([0, 0, 1e-5])
    plus, minus = (direct(basis, params + d) for d in [extra, -extra])
    dp = (abs(plus[0]) ** 2 - abs(minus[0]) ** 2) / 2e-5
    df = (np.conj(plus[1]) * plus[4] - np.conj(minus[1]) * minus[4]) / 2e-5
    assert abs(dp - r["d_p14_dw"]) < 1e-10
    assert abs(df - complex(*r["d_F28_dw"])) < 1e-10


def test_name_sector():
    words = list(permutations((1, 2, 3)))
    symmetric = np.ones(6) / np.sqrt(6)
    for j in (0, 1):
        swap = np.zeros((6, 6))
        for k, word in enumerate(words):
            out = list(word)
            out[j], out[j + 1] = out[j + 1], out[j]
            swap[words.index(tuple(out)), k] = 1
        np.testing.assert_allclose(swap @ symmetric, symmetric)
        outside = swap[:, 0] - np.eye(6)[:, 0]
        assert np.linalg.norm(outside) > 1
        np.testing.assert_array_equal(swap @ outside, -outside)


def test_perturbations_and_receipt():
    expected = json.loads(Path(c.__file__).with_suffix(".json").read_bytes())
    c.b.check(c.run(), expected)
    source = json.loads(c.SOURCE.read_bytes())
    _, _, layers, _ = c.b.setup()
    forecast = c.instrument(layers)
    for key, rec in expected["signals"].items():
        center = np.array(rec["parameters"])
        for signs in product([-1, 1], repeat=3):
            a = forecast(center + c.ERROR * signs)
            assert abs(abs(a[0]) ** 2 - rec["p14"]) < rec["p14_error"]
            assert abs(np.conj(a[1]) * a[4] - complex(*rec["F28"])) < rec["F28_error"]
        for sign in (-1, 1):
            altered = json.loads(json.dumps(source))
            for name, d in (("upper", sign), ("lower", -sign)):
                for row in altered[name][key]["readings"]:
                    row["hop"] += d * c.EPS
                    p, q = row["means"]
                    row["means"] = [
                        p + d * np.sign(q) * c.EPS,
                        q - d * np.sign(p) * c.EPS,
                    ]
            assert np.all(abs(c.infer(altered, key) - center) < c.ERROR)
