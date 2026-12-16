"""Independent range arithmetic and common-offset controls."""

from itertools import product
from math import sqrt
import json
import numpy as np

from . import layer_aperture as la


def test_layer_shifts():
    r = la.report()
    expected = json.loads(la.OUT.read_text())
    assert r["manifest"] == expected["manifest"]
    gs = json.loads(la.guide_scale.OUT.read_text())
    for entry, arm in r["readings"].items():
        m = gs["entries"][entry]["squares"]
        for name, a in [("plane", 1.0), ("colour", 2 * (1 + 1 / sqrt(5)) / 3)]:

            def square(i, j):
                if i == j:
                    return 0.0
                return a * m[str(min(i, j)) + str(max(i, j))] + (1 - a) * (
                    abs(i - j) % 2
                )

            evt = arm[name]

            def rows(i):
                return [
                    square(i, 4) - square(i, 3),
                    square(i, 3) - square(i, 4),
                    square(i, 2) - square(i, 5),
                ]

            np.testing.assert_allclose(evt["centre_3"], rows(3), atol=1e-13, rtol=0)
            np.testing.assert_allclose(evt["centre_4"], rows(4), atol=1e-13, rtol=0)
            for k, v in evt.items():
                np.testing.assert_allclose(
                    v, expected["readings"][entry][name][k], atol=1e-13, rtol=0
                )
            assert abs(evt["moving_ratio"] - (square(3, 5) - 1)) < 1e-13
            assert abs(evt["R_over_F"] - (0.5 if entry == "1235" else 1)) < 1e-13


def test_pairwise_drift():
    # Distinct gains at 3,4 and an arbitrary common offset per stop.
    for predicted in (2.0, 1 + 2 / sqrt(5)):
        contrast = [1.0, -1.0, -predicted]
        z = []
        for x, y in zip(contrast, [8, 4, -3], strict=True):
            plus = np.array([3 + 2 * x, -4 - 3 * x]) + y
            minus = np.array([3, -4])
            z.append([*plus, *minus])

        def diff(arms):
            return arms @ np.array([1, -1, -1, 1])

        good = diff(np.array(z))
        np.testing.assert_allclose(good, 5 * np.array(contrast), atol=1e-13, rtol=0)
        other = 2 if predicted != 2 else 1 + 2 / sqrt(5)
        eps = 0.01
        for signs in product((-1, 1), repeat=8):
            estimates = diff(np.array(z)[[0, 2]] + eps * np.reshape(signs, (2, 4)))
            u, v = estimates
            assert abs(u) > 224 * eps
            assert abs(v + predicted * u) <= 4 * (1 + predicted) * eps + 1e-13
            assert abs(v + other * u) > 4 * (1 + other) * eps


def test_idle_and_moving_controls():
    n = la.lc.n
    for count in range(2):
        q, j, _ = la.lc.stress.frame(1 - count)
        for x in (n.ID / 20, la.lc.prepare(1), la.lc.prepare(-1)):
            if count:
                x = n.B @ x @ n.B.conj().T
            delta = np.vdot(la.SIGN @ np.einsum("kij,ji->ki", q, x), np.ones(20)).real
            if count == 0:
                assert delta == np.vdot(j.sum(axis=0), x).real
            elif np.allclose(x, n.ID / 20):
                assert abs(delta) < 1e-12


def test_pressure_probe():
    data = la.pressure_trial()
    assert json.loads(la.OUT.read_text())["pressure_controls"] == data
    examples = json.loads(la.guide_scale.OUT.read_text())["entries"]
    for guide in examples.values():
        for m in la.ranges(guide):
            for k, p in [(1.0, 0.0), (0.0, 2.0), (-1.0, 1.0), (2.0, -0.5)]:

                def measure(row):
                    q = k * np.array(row["q"]) + p * np.array(row["pressure"])
                    y = (22 - m) @ q
                    # Different gains and additive backgrounds, matched at each stop.
                    return 3 * y[2] - 5 * y[3]

                x0, x1, x2 = map(measure, data["D"][:3])
                y0, y1, y2 = map(measure, data["Z"][:3])
                assert abs(x1 + x0) + abs(y1 - y0) + abs(y2 - (x0 - x2)) < 1e-11
                if k:
                    assert abs((y2 - y0) / y0 - p / k) < 1e-12
                if k + p:
                    assert abs(y2 / x0 - m[2, 4]) < 1e-12


def test_held_identity():
    # Re-form each profile without reading the pressure receipt.
    n = la.lc.n
    diff = 2 * (la.lc.prepare(1) - la.lc.prepare(-1))
    z = (la.mc.table(0, -1, 1) - n.ID) / 2
    first = la.lp.live.questions()

    def record(x):
        return np.array([np.trace(p @ x).real for p in first])

    r0 = record(diff)
    residual = record(n.F @ z @ n.F.conj().T) + record(n.F @ diff @ n.F.conj().T) - r0
    ctl = la.closure()
    assert ctl == json.loads(la.OUT.read_text())["sign_test"]
    assert np.array_equal(32 * residual, ctl["mismatch_times_32"])
    blank = np.trace(first, axis1=1, axis2=2).real / 20
    responsive = 0
    for blocks in la.lp.partitions(8):
        weights = np.zeros(8)
        for block in blocks:
            weights[list(block)] = -np.log(blank[list(block)].sum())
        if abs(r0 @ weights) > 1e-10:
            responsive += 1
            assert abs(residual @ weights) > 1e-10
    assert responsive == 3138


def test_third_stop_rejects_cancelling_coefficients():
    data = la.pressure_trial()
    guide = json.loads(la.guide_scale.OUT.read_text())["entries"]["1235"]
    for d in la.ranges(guide):

        def q_minus_h(key):
            return [(22 - d[2]) @ np.subtract(r["q"], r["pressure"]) for r in data[key]]

        z = q_minus_h("Z")
        assert z[0] > 2.8
        np.testing.assert_allclose(z, [z[0], z[0], 0, z[0]], rtol=0, atol=1e-13)
        np.testing.assert_allclose(q_minus_h("D"), [0, 0, 0, -z[0]], rtol=0, atol=1e-13)
        assert data["D"][3]["odd"][1] == data["Z"][3]["odd"][1] == 0
