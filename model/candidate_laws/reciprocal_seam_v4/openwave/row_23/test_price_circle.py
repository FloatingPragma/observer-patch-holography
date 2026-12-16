"""Assemble the six-word spectrum directly and replay the conditional frequencies."""

from itertools import pairwise, permutations
import json
from math import pi, sin, sqrt

from flint import acb, acb_mat, arb, arb_mat, ctx
import numpy as np

from . import price_circle as pc


def intervals(offset):
    letters = sorted(set(permutations((-3, -3, 1, 1))))

    def layer(which):
        entries = []
        for a in letters:
            price = sum((sum(a[: i + 1]) + e) ** 2 for i, e in enumerate(offset))
            swaps = [a[:i] + (a[i + 1], a[i]) + a[i + 2 :] for i in which]
            entries.append(
                [
                    int(a == b) * arb(price) / 108
                    + (len(which) * (a == b) - swaps.count(b)) * arb.pi() / 4
                    for b in letters
                ]
            )
        return (acb(0, -1) * acb_mat(entries)).exp()

    sweep = layer((0, 2)) * layer((1,))
    lambdas, left, right = sweep.eig(left=True, right=True, algorithm="rump")

    def phase(z):
        x = -z.arg()
        if x < 0:
            x += 2 * arb.pi()
        assert x > 0 and x < 2 * arb.pi()
        return x

    ix = sorted(range(6), key=lambda i: float(phase(lambdas[i])))
    theta = [phase(lambdas[i]) for i in ix]
    x = (
        left
        * acb_mat(
            [[int(a == b) * (1 if a[0] == 1 else -1) for b in letters] for a in letters]
        )
        * right
    )
    y = (
        left
        * acb_mat(
            [[int(tuple(-2 - i for i in a) == b) for b in letters] for a in letters]
        )
        * right
    )
    weight = [[(x[i, j] * x[j, i]).real for j in ix] for i in ix]
    return theta, weight, [y[i, i].real for i in ix]


def test_visible_cycle():
    with ctx.workprec(160):
        th, weight, _ = intervals(pc.FIELD)
        for a, b in pairwise([*th, th[0] + 2 * arb.pi()]):
            assert arb("0.319") < b - a < arb.pi()
        assert all(row[(k + 1) % 6] > arb("0.006") for k, row in enumerate(weight))
        # Include both orientations to also separate the folded positive sine lines.
        angles = [
            b - a if b > a else b - a + 2 * arb.pi()
            for i, a in enumerate(th)
            for j, b in enumerate(th)
            if i != j
        ]
        ring = sorted([arb(0), 2 * arb.pi(), *angles], key=float)
        assert all(b - a > arb("0.059") for a, b in pairwise(ring))
        rows = [
            [
                sum(w * (n * (b - a)).sin() for b, w in zip(th, v, strict=True))
                for a, v in zip(th, weight, strict=True)
            ]
            for n in range(1, 6)
        ]
        assert arb_mat([[1] * 6] + rows).det() < -arb("0.065")
        # X changes sign under a commuting complement on the balanced background.
        th, weight, even = intervals((1, 2, 3))
        assert all(b > a for a, b in pairwise(th))
        assert th[4] - th[0] < arb.pi() < th[5] - th[0]
        assert even[0] > 0 and even[5] > 0 and even[1] < 0
        assert weight[0][5].contains(0) and weight[0][1] > arb("0.45")


def test_guide_and_forecast():
    saved = json.loads(pc.OUT.read_text())
    obs = pc.report()
    for name in ("parked", "offsets", "wiring"):
        assert saved[name] == json.loads(json.dumps(obs[name]))
    source = pc.path.source
    runs = json.loads((source.RUNS / "manifest.json").read_text())["runs"]
    row = next(
        q for q in runs if q["level"] == 1 and q["seed"] == obs["wiring"]["seed"]
    )
    with np.load(source.RUNS / row["archive"]) as a:
        ports, _ = source.native_inputs(a["neighbors"], a["reverse"], a["primary_rows"])
    for route in obs["parked"]:
        assert route[-1] == 4 and not set(route[:-1]).intersection(pc.path.SITES)
        for i, j in pairwise(route):
            assert j in dict(ports[i]).values() and i in dict(ports[j]).values()
    assert len(set(route[0] for route in obs["parked"])) == 4
    for name in ("sharp", "pulses", "response"):
        np.testing.assert_allclose(saved[name], obs[name], rtol=0, atol=1e-10)
    for _, _, g, chi in obs["sharp"]:
        np.testing.assert_allclose((g, chi), (pi / 4, 1 / 108), rtol=0, atol=1e-13)
    error = sqrt(6) / (32 * sin(0.319 / 2)) ** 8
    assert error < 5.6e-6
    for expected, actual in zip(saved["trains"], obs["trains"], strict=True):
        for k in expected:
            np.testing.assert_allclose(expected[k], actual[k], rtol=0, atol=1e-10)
        assert abs(actual["prediction"] - actual["measured"]) < 3e-8
        assert abs(actual["weights"][0] - 1) < 1e-11
        assert sum(map(abs, actual["weights"][1:])) < 1
    short, long = obs["trains"]
    assert short["impulse_average"] > 0.17 and long["impulse_average"] < -0.05
    assert short["measured"] < 0.987 and long["measured"] > 1.025


def test_impulse_and_null():
    f, x, rho = pc.experiment()
    for d, u in f.items():
        np.testing.assert_allclose(
            u, f[0] * np.exp(-1j * d * (12 + 4 * x + d) / 108), rtol=0, atol=1e-12
        )
    np.testing.assert_allclose(pc.pulses(f, x, np.eye(6) / 6), 0.5, rtol=0, atol=1e-12)
    for n in (2, 8):
        np.testing.assert_allclose(
            pc.train(f, x, np.eye(6) / 6, n), 0.5, rtol=0, atol=1e-12
        )
    # Independent slot signs have zero response to all earlier disturbances.
    assert abs(pc.gain(pc.train(f, x, rho, 1)) - 1) < 1e-12
