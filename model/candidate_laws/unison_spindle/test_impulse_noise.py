"""Cross-check what the exchanged hands could have done to the reported field."""
from itertools import product

import numpy as np
import pytest

from ..unison_loom import balance, surface
from . import hand_routes as hr, impulse_noise as noise
from .test_partner import routes


def binary_rank(rows):
    # An odd minor suffices over the reals.
    pivots = {}
    for row in rows:
        mask = sum(1 << int(i) for i in np.flatnonzero(row))
        while mask:
            n = mask.bit_length()
            if n not in pivots:
                pivots[n] = mask
                break
            mask ^= pivots[n]
    return len(pivots)


@pytest.mark.parametrize("level,last,blind", [("L1", 16, 17), ("L2", 86, 87)])
def test_rank(level, last, blind):
    histories = {k:hr.history(k) for k in hr.cf.bookings() if k.startswith(level)}
    info, _, _ = hr.cf.delivery(next(iter(histories)))
    divergence, _ = balance.design(info)
    n = divergence.shape[1]

    def rows(lag):
        return [r.rows(t) for r in histories.values() for t in range(len(r.routes)-lag)]

    a = hr.endpoint(histories, False)
    if level == "L2":
        assert a == dict(last_full=49, first_blind=50, witness=[298])
        assert binary_rank(np.vstack(rows(49))) == n == 480
        assert binary_rank(np.vstack(rows(50))) == 479
        assert not np.vstack(rows(50))[:, 298].any()
        assert tuple(histories["L2-7093"].pairs[298]) == (161, 163)
    else:
        assert a == dict(last_full=None, first_blind=0, witness=[9, 77])
        assert binary_rank(np.vstack(rows(0))) == 118
        assert not np.vstack(rows(0))[:, [9, 77]].any()

    b = hr.endpoint(histories, True)
    assert b["last_full"] == last and b["first_blind"] == blind
    assert binary_rank(np.vstack([divergence, *rows(last)])) == n
    # Construct and test a real nonzero divergence-free counterexample.
    vector = np.zeros(n)
    path = b["witness"]
    for i, j in zip(path, path[1:]):
        edge, = np.flatnonzero(divergence[i]*divergence[j] == -1)
        vector[edge] = divergence[i, edge]
    assert np.count_nonzero(vector) == len(path)-1 >= 5
    assert not (np.vstack([divergence, *rows(blind)]) @ vector).any()
    assert (np.vstack(rows(last)) @ vector).any()


def innovations(cumulative, process):
    """Gaussian comparison in absolute coordinates with an eight-state recursion."""
    cov = np.zeros((8, 8))
    mean = np.zeros(8)
    penalty = 0.
    for i, (row, addition) in enumerate(zip(cumulative, process, strict=True)):
        predicted = cov+addition
        noise_var = 3. if i == len(cumulative)-1 else 1.5
        observed = predicted+noise_var*np.eye(8)
        error = row-mean
        sign, logdet = np.linalg.slogdet(observed)
        assert sign == 1
        penalty += logdet+error @ np.linalg.solve(observed, error)
        gain = np.linalg.solve(observed, predicted).T
        mean += gain @ error
        cov = noise_var*gain
    return .5*penalty


@pytest.mark.parametrize("key", hr.cf.bookings())
def test_history(key):
    info, tape, signs = hr.cf.delivery(key)
    frame = surface.frame(info)
    basis = frame["P"]
    # Opposite endpoint and a different legal appointment order.
    swaps, track = routes(info, frame)
    history = hr.trace(info, -signs)
    assert swaps == sum(history.passages)
    for t, paths in enumerate(history.routes):
        received = np.zeros_like(track[t])
        received[[h for h, _ in paths]] = history.rows(t) @ basis
        np.testing.assert_allclose(received, track[t], atol=2.e-13)
        assert not np.sum(history.rows(t), axis=0).any()

    # Build the cumulative residual from unprojected seam and corner readings.
    _, _, flux, _, _, _, opening, closing, z, force = balance.observations(info, tape, signs)
    actual = closing.copy()
    actual[:-1] += .5*(opening[1:]-actual[:-1])
    residual = (actual+np.cumsum(z @ force.T-flux, axis=0)) @ basis
    panel = noise.observations(key)
    np.testing.assert_allclose(residual, panel.data.reshape(-1, 8).cumsum(axis=0), atol=1.e-10)
    base = 3*balance.ALPHA*(basis.T @ force) @ (force.T @ basis)
    native = innovations(residual, [base]*len(residual))
    pointer = np.diag(frame["k"]**2/(12*frame["alpha"]))
    hands = np.array([25/144*(t.T @ t) for t in track])
    for filt in noise.filters(panel):
        expected = innovations(residual, base+(pointer+hands)/filt.power**2)-native
        assert abs(filt.raw-expected) < 1.e-8
        assert 0 <= filt.allowance(1/filt.power) < 1.e-7


def test_pooled():
    readings = noise.report()
    assert all(r["matched"][0] > 0 for r in readings["by_history"].values())
    combined = readings["combined"]
    both = combined["both"]
    assert both["count"] == 3360
    assert both["matched"] == pytest.approx([35.052438, 4.398480])
    assert both["primitive"] == pytest.approx(34.359293)
    assert both["half"] > np.log(40) and both["quarter"] < 0
    assert both["upper20"] == pytest.approx(.4698852)
    assert both["upper40"] == pytest.approx(.4992550)
    assert combined["pointer"]["upper20"] == pytest.approx(.5176947)
    assert combined["hands"]["primitive"] == pytest.approx(2.736833)
    assert readings["same_write"]["primitive"] == pytest.approx(-.02089556)


@pytest.mark.parametrize("multiplier", [1., 12.])
def test_fourier_bound(multiplier):
    # Integrate all eight discrete kicks exactly after integrating the Gaussian.
    v = np.array([[1., .15], [.15, .55]])
    k = np.diag([.25, .6])
    t = multiplier*np.array([[1., 0.], [0., 1.], [-1., -1.]])
    extra = k+(5/12)**2*(t.T @ t)
    for f in noise.filters(noise.Panel(np.zeros(2), v, k, [t])):
        w = np.linalg.inv(v)-np.linalg.inv(v+extra/f.power**2)
        for a in (0., .1, .5, .8, 1.):
            c = v+a*a*k
            tilt = np.linalg.inv(np.linalg.inv(w)+c)
            norm = np.exp(f.raw)/np.sqrt(np.linalg.det(np.eye(2)+c @ w))
            for shift in (np.zeros(2), np.array([.6, -.2])):
                locations = (a*5/12)*np.array(list(product([-1., 1.], repeat=3))) @ t+shift
                exact = norm*np.mean(np.exp(-.5*((locations @ tilt)*locations).sum(axis=1)))
                assert exact <= np.exp(f.allowance(a))+1.e-12
        if multiplier > 1:
            assert f.allowance(1/f.power) > .01
        with pytest.raises(ValueError):
            f.allowance(1.001)
