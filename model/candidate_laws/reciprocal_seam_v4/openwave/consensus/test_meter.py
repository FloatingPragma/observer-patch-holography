"""Direct independent checks of the order, branches and finite comparisons."""

from math import asin, cos, log, sin, sqrt
from pathlib import Path
import json

import mpmath as mp
import numpy as np
import pytest

from ...runner import check
from . import cut, meter, steady


def saved(module):
    return json.loads(Path(module.__file__).with_suffix(".json").read_bytes())


@pytest.mark.parametrize("module", [meter, steady])
def test_saved(module):
    check(module.read(), saved(module))


def test_two_markers():
    info = saved(meter)
    for case in info["cases"]:
        for arm, s in [("positive", 1), ("negative", -1), ("reference", 0)]:
            record = case[arm]
            t = s * asin(1 / 3)
            x = cos(t) / sqrt(2)
            y = sin(t)
            p = (x * x + y * y) / 2 - x * y * cos(case["angle"])
            assert abs(p - record["odd_from_0"]) < 1e-12
            assert abs(record["joint"][0] - p) < 1e-12
            assert abs(record["joint"][2] - x * x / 2) < 1e-12
            assert record["deficit"] >= -1e-14
            assert abs(record["second_switch"]) > 0.02
        assert (
            abs(case["slopes"][0] - case["slopes"][2] * info["entropy_per_phase"])
            < 1e-8
        )
        assert abs(case["slopes"][1] + case["slopes"][0]) < 1e-8
    assert abs(info["cases"][0]["positive"]["odd_from_0"] - 1 / 18) < 1e-12


def interval_gates(q):
    # Independent closed two-word exponential, no eigenvectors or period logs.
    v = mp.iv
    g = v.pi / 4
    h = v.mpf(q * q) / 108
    d = h / 2
    w = v.sqrt(g * g + d * d)
    u = v.sin(w) / w
    c = v.mpc(v.cos(w), d * u)
    b = v.mpc(0, g * u)
    cc = v.mpc(c.real, -c.imag)
    aphase = v.exp(-v.j * (g + 3 * d))
    bphase = v.exp(-v.j * (g + d))
    return (
        v.matrix(
            [[1, 0, 0], [0, aphase * c, aphase * b], [0, aphase * b, aphase * cc]]
        ),
        v.matrix(
            [
                [bphase * c, bphase * b, 0],
                [bphase * b, bphase * cc, 0],
                [0, 0, v.exp(-v.j * 2 * h)],
            ]
        ),
    )


@pytest.mark.parametrize("q", [1, -3])
def test_interval_algebra(q):
    # Interval enclosures for the nonzero coefficient, positivity and cost.
    v = mp.iv
    old = v.dps
    record = next(
        x for x in saved(steady)["cases"] if x["marker_charge_difference"] == q
    )
    try:
        v.dps = 30
        a, b = interval_gates(q)
        f = a * b
        trace = sum(f[i, i] for i in range(3)) / 3

        def entry(i, j):
            z = f[i, j]
            return z - trace if i == j else z

        def odd(i):
            return (
                entry(i, i) + entry(i + 1, i + 1) - entry(i, i + 1) - entry(i + 1, i)
            ) / 2

        pb = odd(0)
        diff = odd(1) - pb
        k = diff.imag * pb.real - diff.real * pb.imag
        assert k < -0.004 and abs(k - record["normalizer"]) < 1e-13

        def z(i, j):
            m, n = entry(i, j), entry(j, i)
            adj = v.mpc(n.real, -n.imag)
            x, y = (m + adj) / 2, (m - adj) / v.mpc(0, 2)
            return (x * diff.imag - y * diff.real) / k

        for i in range(3):
            assert sum(abs(z(i, j)) for j in range(3)) < 2.6
        de = q * q * (z(1, 1).real + 2 * z(2, 2).real) / 108
        assert abs(de - record["electric_slope"]) < 1e-13
        for gate in (a, b):
            overlap = abs(sum(gate[i, j] for i in range(3) for j in range(3)) / 3)
            assert 3 * (v.pi / 4) ** 2 * (1 - overlap) > v.mpf("0.0000503")
    finally:
        v.dps = old


def test_monitored_and_unmonitored():
    for rec in saved(steady)["cases"]:
        q = rec["marker_charge_difference"]
        s, idx = steady.arm(q)[0]
        z = np.array(rec["tangent_real"]) + 1j * np.array(rec["tangent_imag"])
        # Mixture in an independently reconstructed order, evolve from launch.
        for trial in rec["records"]:
            weights, states = np.linalg.eigh(np.eye(3) / 3 + trial["t"] * z.T)
            for n in (0, 1, 2, 7, 16, 51):
                arrived = np.column_stack(
                    [s.evolve(n, col[np.argsort(idx)])[idx] for col in states.T]
                )
                realized = (arrived * weights) @ arrived.conj().T
                predicted = np.eye(3) / 3 + trial["t"] * (z if n % 2 else z.T)
                np.testing.assert_allclose(realized, predicted, atol=2e-13, rtol=0)
                p = trial["B_register"][0]
                assert (
                    abs(
                        p
                        - (realized[0, 0] + realized[1, 1] - 2 * realized[0, 1].real)
                        / 2
                    )
                    < 1e-12
                )
            # At the reference, measuring before and after B on separate
            # monitored trials resolves motion at unchanged stationary marginals.
            if trial["t"] == 0:
                col = (
                    steady.meter.matrices(steady.arm(q), 2)[0]
                    @ steady.meter.matrices(steady.arm(q), 1)[0].conj().T
                )
                assert (
                    abs(1 - np.trace(abs(col) ** 2) / 3 - trial["monitored_motion"])
                    < 1e-12
                )
        assert abs(rec["entropy_per_total_phase"] * rec["total_slope"] - log(2)) < 1e-12
    assert cut.CHI == 1 / 108
