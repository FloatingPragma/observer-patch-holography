"""Cross-check the charge instrument on delivered Spindle settings."""
from flint import arb
import numpy as np
import pytest

from ..unison import candidate
from ..chime import sphere
from . import hand_memory as hm, memory_rank as mr, law
from .test_overlap_clock import nonlinear_history


KEYS = [k for k in hm.cf.bookings() if k.startswith("L2")]


@pytest.fixture(scope="module")
def panels():
    return {k:hm.panel(k) for k in KEYS}


@pytest.mark.parametrize("key", KEYS)
def test_paths(panels, key):
    # Other endpoint, earliest legal schedule and spectral link exponentials.
    a = panels[key]
    info, tape, signs = hm.cf.delivery(key)
    gates, links, _ = nonlinear_history(info, tape, signs)
    visits, pairs, order, _, _ = candidate.appointments(info)
    words = sphere._codes(info).reshape(len(visits), -1, 3).astype(int)
    matrix = np.tile(np.eye(5), (len(visits), 1, 1))
    latest = np.full(len(visits), -1)
    count = 0
    for t, turn in enumerate(gates):
        matrix = law.STEP @ matrix
        for ids, i, j, _, right in sphere._layers(pairs, visits):
            codes = words[j, t, right]
            swap = (codes//27 != codes//3%3) & ((codes//27+codes//9%3)%2 == 1)
            u = turn[order[ids]]
            matrix[i] = u @ matrix[i]
            matrix[j] = u.conj().transpose(0, 2, 1) @ matrix[j]
            x, y = i[swap], j[swap]
            w = links[t][order[ids[swap]]]
            matrix[x], matrix[y] = w.conj().transpose(0, 2, 1) @ matrix[y], w @ matrix[x]
            latest[x], latest[y] = latest[y], latest[x]
        end, = np.nonzero(signs[t])
        ids = count+np.arange(len(end))
        np.testing.assert_array_equal(a.rows["end"][ids], end)
        np.testing.assert_array_equal(a.previous[ids], latest[end])
        np.testing.assert_allclose(a.path[ids], matrix[end], atol=2.e-7, rtol=0.)
        matrix[end] = np.eye(5)
        latest[end] = ids
        count += len(ids)
    assert count == len(a.rows)
    expected = hm.clock.observations(key, hm.cf.bookings()[key]["receipts"])
    p = abs(a.effects().conj() @ hm.RESET)**2
    np.testing.assert_allclose(np.where(a.rows["plus"], p, 1-p),
                               hm.clock.chance(expected, hm.clock.LOW, hm.clock.LOW*hm.clock.RHO),
                               atol=1.e-8, rtol=0.)


def test_instrument_span(panels):
    for mark in mr.MARKS:
        for parity in (0, 1):
            trials = [mr.designs(p, mark, parity) for p in panels.values()]
            for name, n in zip(("first", "plus", "minus"), (24, 24, 384), strict=True):
                x = np.vstack([d[name] for d in trials])
                assert x.shape[1] == n
                assert np.linalg.svd(x, compute_uv=False)[-1] > .003
            for p in panels.values():
                first, before, after = mr.indices(p, mark, parity, mr.LIMIT)
                assert np.all(p.previous[after] == before)
                assert np.all(p.rows["hops"][first] > 0)
                all_legs = np.concatenate(p.pairs(mark))
                assert np.all(np.isin(p.previous[before], np.r_[-1, all_legs]))
                # There is one invisible direction for effects. Its trace is one.
                e = p.effects()[after]
                hidden = np.diag([1., 1., 1., -1., -1.])
                assert np.max(abs(np.sum((e @ hidden)*e.conj(), axis=1))) < 1.e-8
                assert np.trace(hidden) == 1
                # A trace-zero shift in the block populations is detected.
                shift = np.diag([2., 2., 2., -3., -3.])
                assert np.min(abs(np.sum((e @ shift)*e.conj(), axis=1))) > .49


def test_ball_and_failure(panels):
    key = KEYS[0]
    tables = mr.tables(key, 2)
    for (mark, parity), rows in tables.items():
        expected = mr.designs(panels[key], mark, parity, 2)
        for k, ref in expected.items():
            value = [[float(v.mid()) for v in row] for row in rows[k]]
            np.testing.assert_allclose(value, ref, rtol=0., atol=1.e-12)
    with pytest.raises(ArithmeticError):
        mr.certify([[arb(1), arb(2)], [arb(2), arb(4)]])


def test_bets(panels):
    all_marks = np.concatenate([hm.observations(a) for a in panels.values()])
    d = hm.scores(all_marks)
    assert (d["pairs"], d["odd_plus"], d["even_plus"]) == (2457, 257, 363)
    assert d["log_repeat"] == pytest.approx(123.0090234)
    assert d["odd"] == pytest.approx(51.1605372)
    assert abs(d["even"]) < 1.e-9
    assert .0395 < d["minimum_loss"] < .0396
    for mark, score in ((-1, 69.426003), (1, 53.583020)):
        arm = hm.scores(np.concatenate([hm.observations(a, mark) for a in panels.values()]))
        assert arm["log_repeat"] == pytest.approx(score)
        assert arm["minimum_loss"] > .02


def test_price():
    p = np.linspace(.001, .99, 83)
    q = np.roll(p, 32)
    for fee in (.25, 1., 8., 32.):
        u, cost = hm.price(p, q, fee)
        g = (p-u)/(u*(1-u))
        # Direct eigenvalue on a full five-dimensional preparation.
        v = np.column_stack([np.sqrt(q), np.sqrt(1-q), np.zeros((len(q), 3))])
        matrix = g[:, None, None]*v[:, :, None]*v[:, None, :]
        matrix[:, 0, 0] += fee
        upper = np.linalg.eigvalsh(matrix)[:, -1]
        np.testing.assert_allclose(upper-fee-g*u, cost, atol=1.e-12)
        # Restriction to the minus subspace gives a sharp upper limit.
        effect = v[:, :, None]*v[:, None, :]
        np.testing.assert_allclose(np.linalg.eigvalsh(effect[:, 1:, 1:])[:, -1], 1-q)
