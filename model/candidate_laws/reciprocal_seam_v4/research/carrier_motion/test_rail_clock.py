"""Independent numerical checks for the eleven-mode lag clock."""

import json
from itertools import permutations

import numpy as np
import pytest
from flint import acb, ctx
from scipy.linalg import schur

from . import rail_clock as app
from . import strand_motion
from .test_motion import same, saved


def test_receipt():
    same(json.loads(json.dumps(app.make())), saved("rail_clock"))


def test_visible_lines_and_source_rounding():
    # Eigenvectors are used only here. Check the 1,034 unmonitored
    # probabilities used by the independent Collider generator.
    _, source = app.load()
    s = app.sector(source)
    U = strand_motion.unitary(s)
    data = saved("rail_clock")
    v = np.eye(11)[:, 0]
    with ctx.workprec(192):
        z, V = app.enclose(s).eig(right=True)
        w = [
            abs(V[0, i]) ** 2 / sum(abs(V[k, i]) ** 2 for k in range(11))
            for i in range(11)
        ]
        for n in range(1034):
            y = sum(p * acb(0, n * q.arg()).exp() for p, q in zip(w, z, strict=True))
            assert abs(abs(y) ** 2 - float(abs(v[0]) ** 2)) < app.ROUND
            v = U @ v
        order = sorted(range(11), key=w.__getitem__, reverse=True)
        i, j = order[0], order[7]
        gap = (w[i] / w[j]).log()
        step = (z[j] / z[i]).arg() / gap
        assert data["gap"][0] < gap < data["gap"][1]
        assert data["step"][0] < step < data["step"][1]
        for k, panel in data["panels"].items():
            for t, [lo, hi] in enumerate(panel["times"]):
                assert lo <= t * step <= hi, k
            for r, [lo, hi] in zip(order, panel["weight_intervals"], strict=True):
                assert lo < w[r] < hi
            assert panel["positive_half_turn_pairs"] == [[1, 8], [3, 4], [9, 11]]
            assert panel["rapid_one_delay_phase"][0] > 0.861
            assert panel["rapid_if_same_modular_clock"][1] < 0.038


def test_numpy_fourier_and_relabel():
    a, source = app.load()
    g = app.sector(source)
    T, _ = schur(strand_motion.unitary(g), output="complex")
    z = np.diag(T)
    z = z[np.argsort(np.angle(z))]
    pairs = [(0, 0), *permutations(range(11), 2)]
    A = np.array([[(z[j] / z[i]) ** k for k in range(1023)] for i, j in pairs])
    # Solve the rectangular complex system directly, without Gram products.
    target = np.array(
        [[int(p == l) for l in (app.NARROW, app.RAPID, app.AUX)] for p in pairs]
    )
    D = np.linalg.lstsq(A, target, rcond=None)[0]
    assert abs(A @ D - target).max() < 2e-12
    for home, rows in a["panels"].items():
        ix = list(range(5, 11)) + list(range(5))
        order, origin = app.mask(home, [rows[0], *[rows[i] for i in ix if i]])
        other, key = app.mask(home, rows)
        assert order == other and origin == key
        sample = np.array(rows)[ix, :1023] @ D / a["shots"]
        p, q, r = sample[ix.index(0)]
        gap = np.log(abs(q / r))
        estimate = np.angle(sample[:, 0] / p) / gap
        local = saved("rail_clock")["panels"][home]
        assert np.array_equal(np.argsort(estimate), np.argsort(ix))
        for t, (lo, hi) in enumerate(local["times"]):
            assert lo - 1e-13 <= estimate[ix.index(t)] <= hi + 1e-13
        with pytest.raises(ValueError, match="Repeated"):
            app.mask(home, [rows[0], *rows[:-1]])


def test_sign_control():
    _, source = app.load()
    U = strand_motion.unitary(app.sector(source))

    def kick(R):
        z = R[:, 0].copy()
        z[0] *= 1j
        return abs((R @ z)[0]) ** 2

    v = w = np.eye(11)[:, 0]
    for _ in range(1034):
        assert abs(v[0]) == abs(w[0])
        v, w = U @ v, U.conj() @ w
    assert 0.56223 < kick(U) < 0.56225
    assert 0.06276 < kick(U.conj()) < 0.06278


def test_unread_return_forecast():
    """An ideal coarse intervention at two, preserving all miss coherence."""
    data = saved("rail_clock")
    _, source = app.load()
    s = app.sector(source)
    U = strand_motion.unitary(s)
    two = np.linalg.matrix_power(U, 2)[:, 0]
    yes = np.zeros(11, complex)
    yes[0] = two[0]
    u = np.linalg.matrix_power(U, 3)[0]
    numerical_clear = abs(u @ two) ** 2
    numerical_mark = abs(u @ yes) ** 2 + abs(u @ (two - yes)) ** 2
    with ctx.workprec(192):
        roots = sorted(app.enclose(s).eig(), key=lambda t: t.arg())
        for p in data["panels"].values():
            w = [app.arb(lo).union(app.arb(hi)) for lo, hi in p["weight_intervals"]]
            m = [
                sum(
                    q * roots[k - 1] ** j
                    for q, k in zip(w, p["rank_in_principal_order"], strict=True)
                )
                for j in range(6)
            ]
            clear = abs(m[5]) ** 2
            marked = abs(m[2] * m[3]) ** 2 + abs(m[5] - m[2] * m[3]) ** 2
            assert 0.07076 < clear < 0.07219 and 0.26121 < marked < 0.26766
            assert clear.contains(float(numerical_clear))
            assert marked.contains(float(numerical_mark))
