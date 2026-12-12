"""Check all faces without angular compression and the local time control."""

from fractions import Fraction
import json
from pathlib import Path

import numpy as np
import pytest

HERE = Path(__file__).resolve().parent


def api():
    pytest.importorskip("flint")
    from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.causal.pooled import (
        rate,
    )

    return rate


def gibbs(V):
    W = np.linalg.inv(np.linalg.cholesky(V))
    J = np.kron([[0, 1], [-1, 0]], np.eye(len(W) // 2))
    w, U = np.linalg.eigh(1j * W @ J @ W.T)
    assert abs(w).max() < 2
    a = 2 * np.arctanh(w / 2) / w
    return W.T @ ((U * a) @ U.conj().T).real @ W


def test_all_faces():
    rate = api()
    from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.test_disk import (
        independent,
    )

    points, basis, X, Y = independent(2)
    V = np.block([[X, X * 0], [Y * 0, Y]])
    G = gibbs(V)

    def q(raw):
        return (
            basis.T @ np.array([float(raw.get(tuple(x), 0)) for x in points])
        ) / np.sqrt(18)

    def probe(k):
        return np.r_[q({(k, 0): 1}), np.zeros(len(X))]

    with rate.ctx.workdps(80):
        cases = [
            ("one", t, z, b)
            for t, (z, b) in enumerate(rate.pulse.evolve({(0, 0): rate.arb(1)}, 1))
        ]
        xyz = rate.coordinates(
            rate.disk.axes(2), rate.disk.kernels(24, 2), cases, [1, 2]
        )
        data, mixed = rate.coefficients(*xyz)
        result = rate.integrate(data)
        for i, (_, _, z, b) in enumerate(cases):
            d = np.r_[q(z) - q(b) / 6, q(b)]
            for j, k in enumerate((1, 2)):
                x, y = probe(k), probe(-k)
                np.testing.assert_allclose(x @ G @ d, mixed[i][j], atol=2e-8)
                for index, p in enumerate(rate.STRENGTHS):
                    diff = gibbs(V + p * np.outer(d, d)) - G
                    single = result["change"][i, j, index]
                    for a, factor in [(x, 1), (y, 1), (x + y, 4), (x - y, 0)]:
                        np.testing.assert_allclose(
                            a @ diff @ a / 2, factor * single, atol=2e-8
                        )


def test_work_pair_and_local_clock():
    rate = api()
    loop = rate.pulse.loop
    x, y = (8, 0), (-8, 0)
    gain = Fraction(1, 32)
    for _, _, z, b in rate.pulse.inputs():
        blank = loop.lap(z)
        for sign in (0, 1, -1):
            pair = {x: 1, y: sign}
            work = Fraction(sum(v * v for v in loop.boundary(pair).values()), 108)
            assert work == Fraction(1 + sign**2, 18)
            moved = loop.lap(loop.add((1, z), (1, pair)))
            for pt, value in pair.items():
                assert pt not in b and pt not in blank
                assert -Fraction(moved.get(pt, 0), 3) == -2 * value
            assert work * gain == Fraction(1 + sign**2, 576)


def test_common_report():
    old = json.loads((HERE.parent / "readings.json").read_text())
    new = json.loads((HERE / "readings.json").read_text())
    for series in old["charts"]:
        rows = new["charts"][str(series["period"])]
        assert len(rows) == 8
        for row in rows:
            a, t = row["profile"], row["age"]
            (target,) = [
                v for v in series["records"] if (v["profile"], v["age"]) == (a, t)
            ]
            name = "inner" if row["cut"] == 8 else "outer"
            np.testing.assert_allclose(row["entropy_slope"], target[name], rtol=2e-10)
            losses = -np.array(row["changes"])
            assert np.all(losses > 0) and np.all(np.diff(losses, axis=1) > 0)
            assert np.all(np.array(row["mixed_blank"]) != 0)
        for cut in (8, 16):
            by_age = {
                r["age"]: np.array(r["changes"][r["sites"].index(8)])
                for r in rows
                if r["profile"] == "smooth" and r["cut"] == cut
            }
            assert np.all((by_age[2] - by_age[0]) * (cut - 12) > 0)
