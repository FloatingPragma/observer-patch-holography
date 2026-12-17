"""Full layer checks and hostile clocks on the same registrations."""

import json
from math import cos, cosh, exp, sqrt, tanh

import numpy as np
import pytest
from scipy.linalg import expm

from . import period as p


def sector():
    return p.e.s.dynamics.Sector(
        [(j, j + 1) for j in p.REST],
        {i: 4 if i == 8 else int(i in p.e.PLUS) for i in p.e.ALL},
        [4 * int(i == 9) for i in p.REST],
    )


def test_layer_reduction():
    """Use the actual simultaneous gates incl. all eight-home link energies."""
    s = sector()
    Q = np.array(s.words)
    assert len(Q) == 280
    for layer in s.layers:
        U = expm(-1j * s._generator(layer))
        active = [p.REST[k] for k in layer]
        for y in range(4, 9):
            j = y - 3
            ids = (Q[:, j] == 4) & (Q[:, j + 1] == 0)
            if y - 1 in active:
                ids &= Q[:, j - 1] == 1
            if y + 1 in active:
                ids &= Q[:, j + 2] == 1
            left = np.flatnonzero(ids)
            right = s.swaps[p.REST.index(y)][left]
            assert len(left) > 0 and (Q[right, j + 1] == 4).all()
            local = p.PULSE if y in active else np.eye(2)
            A = U[np.ix_(left, left)] / local[0, 0]
            for a, rows in enumerate((left, right)):
                for b, cols in enumerate((left, right)):
                    actual = U[np.ix_(rows, cols)]
                    assert abs(actual - A * local[a, b]).max() < 2e-13
            # The exterior selection has positive transmission for every input.
            assert np.min((abs(A) ** 2).sum(axis=0)) > 0.24


def test_mixed_control():
    """Actual direct path. One empty guard changes the period test."""
    g = p.b.gates(p.e.archive()["fields_right"])
    initial, _ = p.b.qualify(g, 3)
    w, _ = p.direct(g, initial, 3, 6)
    s = sector()
    words = s.words
    ids = []
    probability = 0
    for (i, q), v in zip(p.e.STATES, w, strict=True):
        if v > 0 and 7 not in q and 5 not in q and 8 in q:
            probability += v
            ids.append(
                words.index(tuple(4 if t == i else int(t in q) for t in p.e.ALL))
            )
    assert abs(probability - 0.0184) < 0.0001
    both = np.array([ids, s.swaps[p.REST.index(6)][ids]])
    # Freeze all observed exterior readings. Compute the two-word submatrices
    # along the registered contact sequence, with no intervening position tap.
    freq = []
    for indices in both.T:
        psi = np.array([1, 0], complex)
        for j in (*p.b.visits(6), 6):
            if j not in p.REST:
                continue
            k = p.REST.index(j)
            # Include all exterior swaps and project after the comparison.
            # At most four input/output words are needed in this block.
            sub = np.unique(np.r_[indices, s.swaps[k][indices]])
            H = s._generator([k])[np.ix_(sub, sub)]
            pos = np.searchsorted(sub, indices)
            psi = expm(-1j * H)[np.ix_(pos, pos)] @ psi
        freq.append(float(abs(psi[0]) ** 2 / (abs(psi) ** 2).sum()))
    assert max(abs(x - 1 / 6) for x in freq) < 1e-14


def test_replay():
    data = p.table()
    assert json.loads(json.dumps(data)) == json.loads(
        (p.HERE / "readings.json").read_text()
    )
    for v in data["results"].values():
        assert v["inverse"]["H_optical_step"] == v["inverse"]["error"] == 0
        for row in v["markers"].values():
            assert row["period_local"] == row["period_at_sender"] == 4
            stops = row["stops"]
            assert [stops[n]["same_given_guard"] for n in (1, 2, 3, 4)] == [
                0.5,
                0,
                0.5,
                1,
            ]
            assert stops[2]["reply"] == 0 < stops[2]["marked_reply"]
            assert stops[4]["reply"] == 2 * stops[4]["marked_reply"]
            assert stops[5]["reply"] > 3e-7
            assert 0 < stops[56]["reply"] < 6e-40
            assert abs(stops[8]["sender_index"] - stops[4]["sender_index"]) == 4
    assert 20 * exp(-3e-7 * 2**26) < 4e-8


def test_nonflat_and_impostors():
    for k, center in ((0.2, 0), (0.16, -2.7), (0.33, 0.4)):
        u = [17 * cosh(k * (j - center)) for j in range(-2, 3)]
        got = p.inverse(u)
        assert abs(got["H_optical_step"] - k) < 1e-13
        assert abs(got["centre"] - center) < 1e-12
        assert got["error"] < 1e-11
        u[-1] += 0.2
        assert p.inverse(u)["error"] > 0.1999
        # Independent recalibration of the physical period destroys identifiability.
        assert max(abs(t * (4 / t) - 4) for t in u) < 1e-13
    for rates in ((1, 2, 2, 1, 1), (1, 1, 2, 3, 1), (1, 1, 2, 4, 1)):
        with pytest.raises(ValueError):
            p.inverse(rates)


def test_resolution():
    for k in (0.1, 0.2, 0.3):
        for e in (0, 0.1, 0.5):
            R = cosh(k * (2 - e)) / cosh(k * e)
            assert abs(p.tolerance(k, e) - (R - 1) / (R + 1)) < 1e-14
        assert abs(p.tolerance(k, 0) - tanh(k) ** 2) < 1e-14
    assert p.tolerance(0.2, 0.5) > 1 / 52
    assert sqrt(p.tolerance(0.2, 0)) < 0.198


def test_static_curvature_and_acceleration():
    from scipy.integrate import quad

    step = 0.2
    # Exponential rates have a positive ordinary second difference but zero curvature.
    rates = [1, 2, 4, 8, 16]
    assert p.signed(rates) == [0, 0, 0]
    with pytest.raises(ValueError):
        p.inverse(rates)
    for sign, f in [(1, cosh), (-1, cos)]:
        u = [f(step * (j - 0.4)) for j in range(-2, 3)]
        for j, value in enumerate(p.signed(u), -1):

            def integrand(t, j=j, f=f, sign=sign):
                return (step - abs(t)) * sign / f(step * (j - 0.4) + t) ** 2

            integrated = quad(integrand, -step, step, points=[0])[0]
            assert sign * value > 0 and abs(value - integrated) < 1e-14
