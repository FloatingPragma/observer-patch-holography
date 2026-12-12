"""Independent radial dynamics, controls and reported bounds."""

import json
from math import exp, log, pi, sqrt
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad

HERE = Path(__file__).parent


def module():
    pytest.importorskip("flint")
    from model.candidate_laws.reciprocal_seam.openwave.row_26.vacuum_release.retarded.cold.region.disk.causal.shell.stress.pooled import (
        pool,
    )

    return pool


def test_margins():
    rows = json.loads((HERE / "readings.json").read_text())
    assert rows.keys() == {"192", "384"}
    for period in rows.values():
        assert len(period) == 6
        for block in period.values():
            assert len(block) == 3
            for score in block:
                assert 0.668938 <= score["inner"][0]
                assert 0.006750 <= score["deficit"][0]
                assert 0.012822 <= score["4"][0]
                assert 0.032158 <= score["5"][0]


def test_annular_identity():
    m = module()
    r = sqrt(931 / 241)
    L = log(r)

    # M(1)=1.4, K>=0 inside 1. M can decrease in the annulus.
    def mass(R):
        return 1.4 * R**3 if R < 1 else 1.4 + 0.3 * (R - 1) - 0.5 * (R - 1) ** 2

    def F(R):
        return quad(lambda u: u * mass(u), 0, R, points=[1])[0]

    pair = 2 * (F(r) - F(1)) / (r * r - 1)
    for beta in (0.75, 15 / 16, 24 / 25):
        J = m.weight(r, beta)

        def avg(fun):
            return quad(lambda x: m.radial(x, r, beta) * fun(exp(x)), 0, L)[0]

        np.testing.assert_allclose(avg(lambda x: 1), 1, atol=3e-15, rtol=0)
        assert min(m.radial(x, r, beta) for x in np.linspace(0, L, 100)) >= -1e-14

        # Direct shell readings, with a nonzero positive pair contraction.
        def release(R):
            return mass(R) - R * (1.3 - R) / beta + R * R

        np.testing.assert_allclose(
            avg(release), 1.4 - (pair - 1.4) / J + avg(lambda R: R * R), rtol=1e-13
        )
        # Incorrect sign on the pressure term must fail this comparison.
        assert (
            abs(
                avg(lambda R: mass(R) + R * (1.3 - R) / beta) - (1.4 - (pair - 1.4) / J)
            )
            > 0.01
        )


def test_sharp_control_and_outer_bound():
    m = module()
    r = sqrt(931 / 241)
    for beta in (0.75, 15 / 16):
        # Zero release, M=R**beta on the annulus and saturated pressure.
        Q = quad(lambda R: 2 * R * R**beta, 1, r)[0] / (r * r - 1)
        np.testing.assert_allclose(1 - (Q - 1) / m.weight(r, beta), 0, atol=1e-14)
    lower = 0.965755
    assert lower - (4 / 3) * (1 - lower) / log(2) > 0.89988


def test_single_tour_independent_check():
    m = module()
    chart = next(
        t
        for t in json.loads((HERE.parents[2] / "readings.json").read_text())["charts"]
        if t["period"] == 384
    )
    a, b = chart["radii"]
    # Single charge-one circulation. Compute W_phase by a separate Fourier sum.
    k = np.arange(384) * pi / 384
    lam = 4 * (np.sin(k[:, None]) ** 2 + np.sin(k) ** 2 + np.sin(k[:, None] - k) ** 2)
    theta = 2 * np.arcsin(np.sqrt(lam) / 6)
    W = np.mean(lam / np.sinc(theta / pi)) / 108
    terms = json.loads((HERE / "readings.json").read_text())["384"]["0,1"]
    for arm in chart["records"]:
        t = arm["age"]
        if t > 2 or arm["profile"] != "one":
            continue
        L = arm["inner"] / a
        Q = (b * arm["outer"] - a * arm["inner"]) / (b * b - a * a)
        for g in range(2, 6):
            J = m.weight(b / a, 1 - 1 / g**2)
            score = (L - (Q - L) / J) / (pi * sqrt(6) * W)
            lo, hi = terms[t][str(g)]
            assert lo <= score <= hi
