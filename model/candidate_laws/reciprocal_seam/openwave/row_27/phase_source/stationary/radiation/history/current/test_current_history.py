"""Check the observed hand quadratures and the local current bounds."""

import json

import numpy as np
from model.candidate_laws.reciprocal_seam.openwave.row_27.phase_source.stationary.radiation.history.current import (
    read as r,
)


def test_meter_round_trip_and_reversal():
    rng = np.random.default_rng(452)
    edges = r.differences(rng.normal(size=(9, 9)))
    for age in (1, 2, 6):
        unsigned, signed = r.meter(age, edges)
        np.testing.assert_allclose(signed, edges, atol=1e-14, rtol=0)
        np.testing.assert_allclose(unsigned, abs(edges), atol=5e-12, rtol=0)
        u, v = r.meter(age, -edges)
        np.testing.assert_allclose(unsigned, u, atol=1e-15)
        np.testing.assert_allclose(signed, -v, atol=1e-15)


def test_local_flux_bound_and_operator():
    rng = np.random.default_rng(156)
    for n in (12, 32, 47):
        lam, T, _ = r.m.sector(n)
        lo = 0.5 + lam * (1 - lam / 9) / 48
        hi = 0.5 + lam * (1 - 7 * lam / 108) / 48
        d = 36 * r.response(n)
        assert np.all(d[lam > 0] >= lo[lam > 0] - 2e-14)
        assert np.all(d[lam > 0] <= hi[lam > 0] + 2e-14)
        for _ in range(3):
            z = rng.normal(size=(n, n))
            edges = r.differences(z)
            cost = r.correction(edges)
            left, right = r.bounds(np.sum(edges**2), r.m.lap(z), 0)
            assert left <= cost <= right
            multiplier = lam - T / (12 * (1 - lam / 36))
            direct = np.sum(r.m.mode_power(z) * multiplier * (1 - lam / 18)) / 36
            np.testing.assert_allclose(direct, cost, rtol=1e-14)


def test_link_and_held_estimates():
    data = r.run()
    r.h.f.verify(data, json.loads((r.HERE / "readings.json").read_text()))
    for steps in data.values():
        first = steps[1]
        assert first["centred"] < 0 < first["hand_only"][0]
        for row in steps[1:]:
            assert row["reversed"] == row["total"]
            assert abs(row["blind"] - row["total"]) < 2e-13
            assert abs(row["wrong_signs"] - row["total"]) > 1e-6
            np.testing.assert_allclose(
                row["age"] ** 2 * first["total"], row["total"], rtol=1e-12
            )
            lo, hi = row["hand_only"]
            a, b = row["with_local_flux"]
            assert lo <= a <= row["total"] <= b <= hi
    both = data["smooth"][2]
    assert max(both["with_local_flux"]) < min(both["disk_estimates"])


def test_two_valid_gradients_with_identical_hand_magnitudes():
    samples = []
    for sign in (-1, 1):
        z = (r.m.radius(32) <= 1).astype(float)
        z[0, 0] += sign / 2
        e = r.differences(z)
        magnitude = abs(e)
        b = r.m.lap(z)[1, 0] ** 2
        restored, parts, gap = r.reconstruct(magnitude, b)
        assert parts == 2 and gap == 6
        np.testing.assert_array_equal(restored, np.sign(np.sum(restored * e)) * e)
        samples.append((magnitude, b, r.correction(restored)))
    np.testing.assert_array_equal(samples[0][0], samples[1][0])
    assert abs(samples[0][1] - samples[1][1]) == 6
    assert abs(samples[0][2] - samples[1][2]) > 1e-5


def test_exact_support_and_separation():
    """Use integer arithmetic to certify every zero and the minimum signal."""
    from math import isqrt

    # The two oriented triangles on every rhombus, including the periodic seam.
    x = np.arange(32**2).reshape((32, 32)) ** 2
    a, b, c = r.differences(x)
    d = r.m.adjacent(c, (0, 1))
    np.testing.assert_array_equal(a, b + d)
    np.testing.assert_array_equal(r.m.adjacent(a, (0, 1)), r.m.adjacent(b, (1, 0)) + d)
    # Three times 9^(age-1) times U is integer. U''=(2−H/9)U'−U.
    low = r.m.radius(32) == 0
    u, v = np.zeros((32, 32), int), -low.astype(int)
    for age in range(1, 7):
        D = r.differences(v)
        denominator = 3 * 9 ** (age - 1)
        unsigned, _ = r.meter(age, D / denominator)
        np.testing.assert_array_equal(unsigned > 0, D != 0)
        assert abs(D).max() < denominator
        assert abs(D[D != 0]).min() == 1
        u, v = v, 18 * v - r.m.lap(v) - 81 * u

    # z(x)=sqrt(18*m^7)/5^7. Enclose each root by adjacent integers scaled
    # by 1e8. A zero is proved by identical linear coefficients per radicand.
    m = np.maximum(0, 25 - r.m.radius(32))
    unit = 10**8
    tab = np.array([isqrt(18 * i**7 * unit**2) for i in range(26)], dtype=np.int64)
    for age in (1, 2):

        def column(z):
            return r.differences(z if age == 1 else 18 * z - r.m.lap(z))

        D = column(tab[m])
        active = D != 0
        for i in range(1, 26):
            assert not column((m == i).astype(int))[~active].any()
        denominator = unit * 5**7 * (3 if age == 1 else 27)
        assert 10000 * (abs(D[active]).min() - 36) > 2 * denominator
        assert abs(D).max() + 36 < denominator
        unsigned, _ = r.meter(age, D / denominator)
        np.testing.assert_array_equal(unsigned > 0, active)
