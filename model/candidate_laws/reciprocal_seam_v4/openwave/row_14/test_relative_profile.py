"""Exact Hermitian inequalities on per-attempt signed lag banks."""

from math import comb
import json
from pathlib import Path

import numpy as np

from ...runner import check
from . import relative_profile as m

SAVED = json.loads(Path(m.__file__).with_suffix(".json").read_bytes())


def test_replay_and_geometry():
    check(m.read(), SAVED)
    data = m.a.e.m.sector(12)[0]
    rows = m.a.layouts(data, 1)
    cuts = data[3][rows[:, 0]]
    np.testing.assert_array_equal(cuts[:, :10], data[3][rows[:, 1], :10])
    weights = m.weights(cuts)
    words = data[0][rows[:, 0], :10]
    q = np.array(m.a.e.m.Q)[words]
    x = np.where(words != 0)[1].reshape(-1, 9)
    zero = np.arange(10)[None, :] - x[:, 4:5]
    c = np.stack(
        [weights[f"like{d}"] - 3 * weights[f"unlike{d}"] for d in m.LAGS], axis=1
    )
    assert (q.sum(1) == 3).all() and (c.sum(1) == -3).all()
    assert len(np.unique(q, axis=0)) == 840
    assert len(np.unique(c, axis=0)) == 296
    # Equal full autocorrelations are exactly the same here up to translation
    # and reversal of the charge sequence. The occupied neutral sites can vary.
    trimmed = [tuple(np.trim_zeros(row)) for row in q]
    assert len({min(row, row[::-1]) for row in trimmed}) == 296
    for k in (0, 0.37, np.pi / 6, np.pi / 3, np.pi):
        direct = abs((q * np.exp(1j * k * zero)).sum(1) / 3) ** 2
        np.testing.assert_allclose(
            direct, 1 + 2 * c @ (np.cos(k * m.LAGS) - 1) / 9, atol=1e-13, rtol=0
        )
    moment = 3 * (q * zero**2).sum(1) - (q * zero).sum(1) ** 2
    np.testing.assert_array_equal(c @ (m.LAGS**2), moment)
    assert moment.min() < 0 < moment.max()


def positive(bank):
    # Sylvester on twice the 3x3 Hermitian form. Use Python integers throughout.
    a, b, c, d, e, f, g, h, i = map(int, bank)
    u, v = 2 * d - a - b, a + b - 2 * e
    w, x = 2 * f - a - c, a + c - 2 * g
    y, z = 2 * h - b - c, b + c - 2 * i
    assert a > 0 and 4 * a * b > u * u + v * v
    assert (
        4 * a * b * c
        - a * (y * y + z * z)
        - b * (w * w + x * x)
        - c * (u * u + v * v)
        + (u * y - v * z) * w
        + (u * z + v * y) * x
    ) > 0


def banks(row):
    p = np.array(row["pass_rate"], dtype=object)
    like = np.array([row[f"like{d}"] for d in m.LAGS], dtype=object)
    unlike = np.array([row[f"unlike{d}"] for d in m.LAGS], dtype=object)
    return p, like - 3 * unlike, like + unlike


def test_uniform_pitch():
    # l_d(t) = (1 - T_d(1-2t))/(2t), for t from 0 to 1.
    terms = [np.zeros(9, dtype=object), np.array([1] + [0] * 8, dtype=object)]
    for d in range(1, 9):
        v = 2 * terms[d] - terms[d - 1]
        v[0] += 2
        v[1:] -= 4 * terms[d][:-1]
        terms.append(v)
    # On each of 16 subintervals, transform degree-eight monomials to
    # Bernstein coordinates times a common positive 16**8 * 280.
    transform = np.array(
        [
            [
                16 ** (8 - r)
                * sum(
                    comb(r, h) * a ** (r - h) * comb(i, h) * (280 // comb(8, h))
                    for h in range(min(r, i) + 1)
                )
                for r in range(9)
            ]
            for a in range(16)
            for i in range(9)
        ],
        dtype=object,
    )
    for rows in SAVED["series"].values():
        for row in rows.values():
            p, cross, _ = banks(row)
            coeff = -20 * np.array(terms[1:]).T @ cross
            coeff[0] -= 9 * p + SAVED["unit"] // 10
            for bank in transform @ coeff:
                positive(bank)


def test_signed_lag_ranges():
    # Bounds expressed in thousandths per pass. Keep the margin in integer units.
    limits = {
        "full": ((-24310, -9030), (1860, 2540), (150, 825), (1520, 1680), (-205, -40)),
        "triples": (
            (-11480, -700),
            (1200, 1620),
            (-520, -110),
            (1500, 1640),
            (-210, -80),
        ),
        "unfiltered": (
            (-20760, -8230),
            (1820, 2380),
            (110, 670),
            (1550, 1720),
            (-170, -2),
        ),
    }
    for rows in SAVED["series"].values():
        for key, row in rows.items():
            p, cross, count = banks(row)
            positive(
                p
                - {"full": 117000000, "triples": 34900000, "unfiltered": 117000000}[key]
            )
            d, q1, delta1, q2, delta2 = limits[key]

            def compare(form, denom, bounds):
                lo, hi = bounds
                positive(1000 * form - denom * lo * p)
                positive(denom * hi * p - 1000 * form)

            compare(np.arange(1, 10, dtype=object) ** 2 @ cross, 9, d)
            # 2(cos(k d)-1), with sqrt(3) bracketed by rational endpoints.
            for w, scale, q, delta in [
                ([-1, -3, -4, -3, -1, 0, -1, -3, -4], 1, q2, delta2),
                *[
                    (
                        [
                            s - 2000000,
                            -1000000,
                            -2000000,
                            -3000000,
                            -s - 2000000,
                            -4000000,
                            -s - 2000000,
                            -3000000,
                            -2000000,
                        ],
                        10**6,
                        q1,
                        delta1,
                    )
                    for s in (1732050, 1732051)
                ],
            ]:
                v = np.array(w, dtype=object)
                compare(9 * scale * p + v @ cross, 9 * scale, q)
                compare(v @ (7 * cross + count), 63 * scale, delta)


def test_all_cutoffs_and_centroid():
    for t, rows in SAVED["series"].items():
        for key in ("full", "unfiltered"):
            p, cross, count = banks(rows[key])
            # 120 times the like-minus-unlike difference of distance distributions.
            dist = 7 * cross + count
            for bank in dist.cumsum(axis=0)[:-1]:
                positive(1000 * bank - 120 * 2 * p - 24 * SAVED["unit"] // 100)
            bound = {"52": 1129, "64": 1823}[t] if key == "full" else 850
            positive(
                -5000 * (np.arange(1, 10, dtype=object) ** 2 @ dist)
                - 120 * 7 * bound * p
            )
    data = m.a.e.m.sector(12)[0]
    q = np.array(m.a.e.m.Q)[data[0][m.a.layouts(data, 1)[:, 0], :10]]
    x = np.arange(10)
    sq = (7 * x - (q != 0) @ x[:, None]) ** 2
    r = ((6 * (q == -3).astype(int) - (q == 1).astype(int)) * sq).sum(1)
    dist = m.weights(data[3][m.a.layouts(data, 1)[:, 0]])
    diff = sum(d * d * (5 * dist[f"unlike{d}"] - 2 * dist[f"like{d}"]) for d in m.LAGS)
    np.testing.assert_array_equal(r, 7 * diff)
