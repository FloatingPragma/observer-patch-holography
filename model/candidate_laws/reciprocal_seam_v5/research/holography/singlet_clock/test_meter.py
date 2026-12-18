"""Audit local preparation and the two widely separated free readings."""

import json

import numpy as np
import pytest

from . import after, charge as c, meter as m, replay, spectrum as s


def stored():
    return json.loads((replay.HERE / "herald.json").read_bytes())


def test_terminal_counts():
    actual = after.report()
    assert actual == stored()
    assert m.balance_limit() < 2e-14


def test_frequency_from_totals_alone():
    record = stored()
    for o, rows in enumerate(record["runs"]):
        signals = [v for row in rows for site in row["lower"]["hits"] for v in site]
        bounds = after.intervals(signals)
        freq = (.797618072, .867260101)[o]
        assert (bounds[:, 0] < freq).all() and (bounds[:, 1] > freq).all()
        assert bounds[:, 0].min() > (.787, .862)[o]
        assert bounds[:, 1].max() < (.808, .873)[o]
        for signal in signals:
            theta, amplitude, err = after.frequency(signal)
            assert abs(theta-freq) < 5e-5
            assert amplitude > .068 and err < .007
        # A constant probability series supplies no frequency information.
        flat = np.full((1, after.LENGTH), after.CURVE_N//2)
        np.testing.assert_allclose(after.intervals(flat), [[0, np.pi]], atol=1e-14, rtol=0)


@pytest.mark.parametrize("o", (0, 1))
def test_free_after_acceptance(o):
    x, kept, gate = m.prepare(o)
    direct = m.direct(o)
    assert np.linalg.norm(direct-x, axis=0).max() < 2e-9
    assert (np.diff(kept, axis=0) <= 1e-15).all()
    assert (kept[-1] > 14e-6).all() and (kept[-1] < 24e-6).all()
    _, u, d = c.sweep(o)
    lines = s.calibrate(u, d)
    state = direct/np.linalg.norm(direct, axis=0)
    components = abs(lines.vectors.conj().T @ state)**2
    remaining = 1-components[[0, 2]].sum(axis=0)
    # Allow 3e-12 error per ordinary or kicked list, including unitary
    # evaluation, and a separate 1e-9 product allowance on the successful map.
    time = sum(k for _, k, _ in m.METERS[o])*sum(m.ROUNDS)
    error = time*3e-12/6+1e-9+m.balance_limit()
    # Pure-state trace distance to the normalized trial is at most the
    # orthogonal vector error divided by the lower bound on success amplitude.
    distance = error/(np.linalg.norm(direct, axis=0)-error)
    assert np.max(distance) < .001
    assert np.max(np.sqrt(remaining)+distance+1e-6) < .018
    # Repeatability at every later list. The amplitude is on the normalized pair.
    for site in m.RECEIVERS[o]:
        q = np.repeat(c.LOWER[:, site], 5)
        element = abs(np.vdot(lines.vectors[:, 0], q*lines.vectors[:, 2]))
        amplitude = 2*element*np.sqrt(components[0]*components[2])/(1-remaining)
        assert np.min(amplitude) > .0688
    assert 2*.068*np.cos(.87/2)-2*.018 > .08
    w, target = after.scores(o)
    prices = after.delayed(x/np.sqrt(kept[-1]), gate, w)
    assert min(prices) > target-.0004
    # Compare every simulated terminal rate with an independently powered OPH answer.
    p = after.curves(o, x/np.sqrt(kept[-1]), gate)
    det = np.repeat(c.LOWER[:, m.RECEIVERS[o]], 5, axis=0).astype(float)
    expected = []
    for stop in after.STOPS:
        v = np.linalg.matrix_power(u, stop) @ state
        block = []
        for _ in range(after.LENGTH):
            block.append((abs(v)**2).T @ det)
            v = u @ v
        expected.append(block)
    np.testing.assert_allclose(p, np.array(expected).transpose(2, 3, 0, 1),
                               rtol=0, atol=1e-6)
    rates = np.array([row["lower"]["hits"] for row in stored()["runs"][o]])/after.CURVE_N
    assert abs(p-rates).max() <= after.HALF


@pytest.mark.parametrize("o", (0, 1))
def test_changes_of_apparatus(o):
    _, u, d = c.sweep(o)
    v = s.calibrate(u, d).vectors[:, :4]
    marked = m.marked(o)
    rate = np.trace(marked, axis1=1, axis2=2).real
    np.testing.assert_allclose(rate, 1/(36*2**18), rtol=1e-7, atol=0)
    assert max(np.trace(v.conj().T @ marked @ v, axis1=1, axis2=2).real/rate) < .002
    # Omit coupling, halve it, or let every meter see one extra list.
    for angle, late, ceiling in ((0, 0, 1e-13), (m.ANGLE/2, 0, 1e-9)):
        _, passes, _ = m.prepare(o, angle, late)
        assert max(passes[-1]) < ceiling
    x, passes, _ = m.prepare(o, late=1)
    assert min(passes[-1]) > 14e-6
    assert min((abs(v.conj().T @ x)**2).sum(axis=0)/passes[-1]) > .999
