"""Independent local probabilities, controls, energy zero and held beats."""

import json
from math import acos, acosh, cos, hypot, pi, sin, sqrt
import numpy as np

from . import spatial_gap as s


def test_held_comparisons():
    old = json.loads(s.OUT.read_bytes())
    src = json.loads(s.INPUT.read_bytes())
    result = s.report(src)
    assert old["manifest"] == result["manifest"]
    assert len(result["comparisons"]) == 108
    assert set(range(6)) == {r["group"] for r in result["comparisons"]}
    passed = [r for r in result["comparisons"] if r["accepted"]]
    assert len(passed) == 36
    for r in result["comparisons"]:
        assert r["accepted"] == r["key"].startswith("uniform_")
        assert r["inside"] is (True if r["accepted"] else None)
    for key, rec in result["profiles"].items():
        prior = old["profiles"][key]
        if not rec["accepted"]:
            assert rec["largest_miss"] > 0.0012
            continue
        for name in rec["bounds"]:
            np.testing.assert_allclose(
                prior["bounds"][name], rec["bounds"][name], rtol=0, atol=2e-11
            )
        g = pi / 4
        e = (2 * int(key.split("_")[1]) + 3) / 72
        w = hypot(g, e)
        p = (g * sin(w) / w) ** 2
        c = cos(w) ** 2 - (e * sin(w) / w) ** 2 + p
        delta = acos(c)
        k = acosh(1 + (1 - c) / p)
        mass = 2 * sin(delta / 2)
        inertia = sin(delta) / p
        for name, truth in zip(
            (
                "transfer",
                "intercept",
                "kappa",
                "length",
                "mass_term",
                "half_gap",
                "inertia",
            ),
            (p, c, k, 1 / k, mass, delta, inertia),
            strict=True,
        ):
            lo, hi = rec["bounds"][name]
            assert lo < truth < hi
        lo, hi = rec["speed_ratio"]
        assert 1.000026 < lo < sqrt(delta * inertia) / k < hi < 1.000235
        assert hi - lo < 4e-8


def test_both_cells_and_common_offsets():
    source = json.loads(s.INPUT.read_bytes())["sources"][0]
    for row in source["settings"]:
        sector, ix = s.guide(source, row)
        u = s.step(sector, ix)
        for t in s.TILTS:
            a, b = s.shoot(u, t)
            _, shifted = s.shoot(u * np.exp(-0.59j), t)
            np.testing.assert_allclose(b, shifted, rtol=0, atol=1e-14)
            v = (-np.exp(-t)) ** np.arange(4)
            v /= np.linalg.norm(v)
            for j, ray in enumerate(s.RAYS):
                launch = np.zeros(8, complex)
                launch[ix] = np.kron(v, ray)
                y = sector.evolve(2, launch)[ix].reshape(4, 2)
                for cell in (1, 2):
                    assert abs(abs(np.vdot(ray, y[cell])) ** 2 - b[cell - 1, j]) < 1e-12
                    if j < 2:
                        assert (
                            abs(np.linalg.norm(y[cell]) ** 2 - b[cell - 1, 6 + j])
                            < 1e-12
                        )
                    assert abs(a[cell - 1] - abs(v[cell]) ** 2) < 1e-12


def test_finite_spatial_solution():
    # At the predicted pole a repeated spinor exists which has no
    # change in either interior cell save for the common reference phase.
    src = json.loads(s.INPUT.read_bytes())["sources"][0]
    for row in src["settings"]:
        if row["pattern"] != "uniform":
            continue
        u = s.step(*s.guide(src, row))
        a, b = [
            s.trace_interval(w[0], obs[0])
            for w, obs in (s.shoot(u, t) for t in s.TILTS[:2])
        ]
        k = s.infer(a, b)[1, 2]
        control = []
        for t in (k, -k, 0.0, 2 * k):
            v = (-np.exp(-t)) ** np.arange(4)
            v /= np.linalg.norm(v)
            embedding = np.kron(v[:, None], np.eye(2))
            transfer = (u @ embedding)[2:4] / v[1]
            # Choose the sign of the unit-determinant lift continuously.
            phase = np.trace(transfer) / abs(np.trace(transfer))
            out = ((u - phase * np.eye(8)) @ embedding)[2:6]
            control.append(np.linalg.svd(out, compute_uv=False)[-1])
        assert max(control[:2]) < 1e-11 and min(control[2:]) > 0.005
