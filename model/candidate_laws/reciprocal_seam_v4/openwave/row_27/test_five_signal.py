"""Verify the exact two-way reconstruction, its shortest window and unseen stops."""

import json
import numpy as np
import pytest
from sympy import Matrix, Rational as R, diag

from . import five_history as h, five_signal as s

DATA = json.loads(h.OUT.read_bytes())
ONE = s.BASE


def close(x, y, tol=2e-12):
    np.testing.assert_allclose(x, y, rtol=0, atol=tol)


def test_all_effects_against_independent_propagation():
    ops = h.statistics()
    assert tuple(h.STOPS[:7]) == s.STOPS
    assert tuple(h.five.VISITS) == s.VISITS
    assert set(t for t, _ in h.effects()) == set(h.STOPS)
    for (site, t), a in h.effects():
        row = np.array(s.schedule()[site, t], float)
        close(np.einsum("k,kij->ij", row, ops), a.mean(axis=0))
        assert np.linalg.eigvalsh(a).min() > -1e-12
        assert np.linalg.eigvalsh(a).max() < 1 + 1e-12
    before = (s.BASE, 0, 0, 0, 0, 0)
    for site, n in ((4, 6), (0, 11)):
        for t in range(32):
            if t < n:
                assert s.schedule()[site, t] == before
            elif (t - n) % 4:
                assert s.schedule()[site, t] == s.schedule()[site, t - 1]


def test_exact_link_and_precision():
    m = s.centred()
    v, common = s.link()
    assert v.T * m == Matrix.zeros(1, 6)
    assert m.rank() == 6 and v[4] == 1
    assert common[0] > R(87, 1000) and min(common) > 0
    assert max(abs(d) for d in v) == 1
    for site in (0, 4):
        assert sum(
            abs(a) for a, (b, _) in zip(v, s.STOPS, strict=True) if b == site
        ) < R(17, 10)
    m.row_del(4)
    inv = m.inv()
    assert sum(map(abs, inv[0, :])) < 18 and sum(map(abs, inv[4, :])) < 66
    assert max(sum(map(abs, inv[j, :])) for j in range(6)) < 68
    error = R(1, 10**6)
    # In units divided by the true gain. Each offset-subtracted rate costs
    # 4 eps for gain >= 1/2, and the shared witness costs 6.8 eps.
    amp = 4 + R(34, 5) * (R(2, 3) + 4 * error) / (R(87, 1000) - R(34, 5) * error)
    assert amp < 57
    assert (66 + 3 * 18) * amp / (1 - 18 * amp * error) < 6900
    with pytest.raises(ValueError):
        s.reconstruct([0] * 7)


def test_eighteen_counts_insufficient_with_unknown_gains():
    # x is the uniform mixed triple. v changes only one transmitter's
    # centred responses on all six stops available by count 18.
    x = Matrix([1, ONE, ONE, ONE, 1, ONE / 9])
    m = s.centred()[:6, :]
    d = diag(*[int(i == 0) for i, _ in s.STOPS[:6]])
    v = m.inv() * d * m * x
    gram = Matrix(
        [
            [27, 9, 9, 9, 27, 1],
            [9, 9, 3, 3, 15, 1],
            [9, 3, 9, 3, 15, 1],
            [9, 3, 3, 9, 15, 1],
            [27, 15, 15, 15, 57, 3],
            [1, 1, 1, 1, 3, 1],
        ]
    )
    ops = h.statistics()
    close(np.einsum("aij,bji->ab", ops, ops), np.array(gram, float))
    assert gram.det() == 51840
    coeff = gram.inv() * v
    # Norm bound from the identity, projectors and Q=P+2 T*P'T.
    assert sum(abs(c) * w for c, w in zip(coeff, [1, 1, 1, 1, 3, 1], strict=True)) < 24
    t = R(1, 1024)
    assert 24 * t < R(1, 27)
    denominator = 1 + t * v[0]
    y = (x + t * v) / denominator
    assert y[4] - x[4] > R(19, 1000)
    first = s.centred() * x
    altered = s.centred() * y
    rates = []
    for i, (site, _) in enumerate(s.STOPS):
        ratio = denominator / (1 + t * int(site == 0))
        assert R(99, 100) < ratio < 1
        # A blind output gives a hit with probability 1/3.
        measured = (1 - ratio) * ONE + ratio * (ONE + altered[i])
        rates.append(measured - ONE)
    assert list(first[:6]) == rates[:6]
    assert rates[6] - first[6] > R(14, 10000)
    result, gs = s.reconstruct(rates)
    assert result == y and gs[4] == denominator and gs[0] == denominator / (1 + t)


def decode(row):
    v = [R(k, h.UNIT) - ONE for k in row["matches"]]
    # Separate gains and arbitrary offsets, known here only to generate the data.
    gains = {0: R(3, 5), 4: R(7, 8)}
    offsets = {0: R(1, 8), 4: R(1, 32)}
    recorded = [
        offsets[site] + gains[site] * (z + ONE)
        for z, (site, _) in zip(v, h.STOPS, strict=True)
    ]
    early = [
        z - (offsets[i] + gains[i] * ONE)
        for z, (i, _) in zip(recorded[:7], s.STOPS, strict=True)
    ]
    x, g = s.reconstruct(early)
    return recorded, x, g, offsets, gains


def test_replay_and_held_returns():
    replay = h.report()
    assert DATA.keys() == replay.keys()
    for k in DATA.keys() - {"records", "weights"}:
        assert DATA[k] == replay[k]
    assert DATA["records"].keys() == replay["records"].keys()
    assert DATA["weights"].keys() == replay["weights"].keys()
    for k, w in DATA["weights"].items():
        close(w, replay["weights"][k], 2)
    for label, row in DATA["records"].items():
        for k, v in row.items():
            if v is not None:
                close(v, replay["records"][label][k], 2)
        actual, x, g, b, true = decode(row)
        close(np.array(x, float).ravel(), np.array(row["moments"]) / h.UNIT, 2e-10)
        for i in (0, 4):
            assert abs(g[i] - true[i]) < 1e-10
        predicted = s.operator(h.STOPS[7:]) * x
        for (site, _), rate, ref in zip(
            h.STOPS[7:], predicted, actual[7:], strict=True
        ):
            assert abs(b[site] + g[site] * rate - ref) < 1e-10
    # A time-dependent gain violates a held prediction even if it matches all training data.
    row = DATA["records"]["source_plus"]
    actual, x, g, b, true = decode(row)
    predicted = b[4] + g[4] * (s.operator(h.STOPS[7:8]) * x)[0]
    drifted = actual[7] + R(1, 100) * (R(row["matches"][7], h.UNIT) - ONE)
    assert abs(predicted - drifted) > R(1, 1000)


def test_stationary_sources_and_controls():
    x = dict(h.inputs())
    b = h.statistics()
    y = np.einsum("aij,ji->a", b, x["reference"]).real
    close(x["reference"], h.five.middle())
    for name, (direction, n) in h.DIRECTIONS.items():
        a, c = x[name + "_minus"], x[name + "_plus"]
        p, f, q, alt = direction
        d = np.array([0, p, p, f, q, alt], float) / n
        close(np.einsum("aij,ji->a", b, c), y + d)
        close(np.einsum("aij,ji->a", b, a), y - d)
        assert np.linalg.eigvalsh(a).min() > 0 and np.linalg.eigvalsh(c).min() > 0
        for w in (a, c):
            # Membership in the permutation span ensures common colour invariance.
            weights = np.linalg.lstsq(b.reshape(6, -1).T, w.ravel(), rcond=None)[0]
            close(np.einsum("a,aij->ij", weights, b), w)
        if name in ("source", "sign"):
            delta = (a - c).reshape((3,) * 6)
            for j in range(3):
                close(delta.trace(axis1=j, axis2=3 + j), 0)
    # On this stationary family L=R, a first full-rank calibrated response
    # matrix is available at 14. Before that sharp sources can be hidden.
    r = s.operator()[:4, :]
    r[:, 1] += r[:, 2]
    p = r[:, [1, 3, 4, 5]]
    assert p.det() != 0
    assert sum(map(abs, p.inv()[2, :])) < 74
    delta = Matrix(h.DIRECTIONS["hidden"][0]) / 603
    assert p * delta == Matrix([0, 0, 0, R(168625, 823296)])
    assert p[:, 3] == Matrix([0, R(45, 1024), 0, R(2019, 16384)])
    # The first two arrivals on opposite directions eliminate the far pair.
    assert 768 * p[2, :] - 640 * p[0, :] == Matrix([[-67, 0, 31, 0]])


def test_response_centres_and_fixed_score_control():
    def centres(key):
        m = DATA["records"][key]["matches"]
        a, b, c, _, d = [R(x, h.UNIT) - ONE for x in m[:5]]
        assert min(a, b, c, d) > 0
        return np.array([6 + 4 * b / (a + b), 11 + 4 * d / (c + d)], float)

    close(centres("source_minus"), [9.66667147, 14.76289643], 1e-8)
    close(centres("source_plus"), [9.67510882, 14.75096908], 1e-8)
    assert min(centres("sign_plus") - centres("sign_minus")) > 0.0006
    assert s.operator()[[0, 1, 2, 4], 4] == Matrix(
        [-R(1, 64), R(19, 512), R(7, 256), R(97, 4096)]
    )
    assert s.operator()[4, 5] == R(45, 1024)
