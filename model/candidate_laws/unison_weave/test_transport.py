"""Check delayed transfer against direct propagation and dense Gaussian noise."""
import numpy as np

from ..unison.round_screen import law as arc
from ..unison_dwell import read
from . import law, transport


def chain(n=8):
    g = np.diff(np.eye(n), axis=0) * np.linspace(.8, 1.2, n-1)[:, None]
    g /= np.linspace(.9, 1.1, n)
    K = g.T@g + .07*np.eye(n)
    return g, K, np.linalg.eigh(K)


def test_distances_and_lags_by_individual_kicks():
    g, K, eig = chain()
    n, t, h = len(K), 12, arc.H
    drives = np.random.default_rng(860).integers(-1, 2, (t, n-1, 2))
    direct = np.zeros((t, n, 6))
    for s, e, a in zip(*np.nonzero(drives)):
        x, p = np.zeros(n), drives[s, e, a]*g[e]
        direct[s, :, a] += p
        for i in range(s+1, t):
            x += h*p
            p -= h/2 * (K@x)
            p -= h/2 * (K@x)
            for j in range(n):
                distance = min(abs(j-e), abs(j-e-1))
                if distance > i-s:
                    assert p[j] == 0.
                direct[i, j, (2 if distance < 2 else 4)+a] += p[j]
    forecast = transport.split(g, eig, drives)
    np.testing.assert_allclose(forecast, direct, atol=1e-12, rtol=0)
    assert np.any(np.abs(forecast[2:, :, 4:]) > .1)
    prefix = transport.split(g, eig, drives[:7])
    np.testing.assert_allclose(forecast[:7], prefix, atol=1e-12, rtol=0)


def test_whiten_all_columns_against_dense_joint_noise():
    _, K, eig = chain()
    n, t, h, s = len(K), 6, arc.H, arc.S
    # Independent noise columns, two half-kicks, imprecision and drift every step.
    d = 2+4*t
    basis = iter(np.eye(n*d).reshape(d, n, n*d))
    x, p = np.sqrt(1.5)*next(basis), np.sqrt(1.5)*next(basis)
    recoil = np.linalg.cholesky(s/4*K)
    outputs = []
    for _ in range(t):
        p += recoil @ next(basis) - h/2*(K@x)
        outputs.append(p + next(basis)/np.sqrt(2*s))
        x += h*p + np.sqrt(s/2)*next(basis)
        p += recoil @ next(basis) - h/2*(K@x)
    L = np.vstack(outputs)
    A = np.random.default_rng(447).normal(size=(t*n, 7))
    exact = A.T @ np.linalg.solve(L@L.T, A)
    gram = transport.gram(eig, A.reshape(t, n, 7))
    np.testing.assert_allclose(gram, exact, atol=1e-12, rtol=0)
    fit = transport.rate_score(gram, t*n)
    # Refit with the signed far column removed. Compare actual costs.
    def loss(cols):
        B = exact[np.ix_(cols, cols)]
        v = exact[0, cols]
        return exact[0, 0]-v@np.linalg.solve(B, v)
    delta = (loss([1, 2, 3, 4, 6])-loss([1, 2, 3, 4, 5, 6]))/2
    np.testing.assert_allclose(fit["drop_far_signed_refit_nats"], delta, atol=1e-12)


def test_hand_forecast_uses_no_sign_values_or_rates():
    info, tape, signs, _ = read.receive(law.HERE / "records/L1-7302")
    raw = transport.carried(info, tape, signs)
    z = tape["lo"] - tape["hi"]
    alt = transport.carried(info, dict(lo=z, hi=np.zeros_like(z)), -signs)
    np.testing.assert_array_equal(raw[:, 1:], alt[:, 1:])
    np.testing.assert_array_equal(raw[:, 0], 1-alt[:, 0])
    assert raw[:, -1].min() == 2
    assert np.max(np.abs(raw[:, 1]-raw[:, 2])) > .1


def test_wilson_central_gradient_and_frame_free_product():
    info, tape, _, _ = read.receive(law.HERE / "records/L1-7302")
    q, force, _ = transport.wilson(info, tape)
    eps = 1e-5
    plus = transport.wilson(info, tape, epsilon=eps)[2]
    minus = transport.wilson(info, tape, epsilon=-eps)[2]
    # The metric -(1/5) tr(XY) pairs with i diag(2,2,2,-3,-3)/5.
    np.testing.assert_allclose(5*(plus-minus)/(2*eps), force, rtol=0, atol=2e-9)
    z = np.sqrt(arc.S)/2 * (tape["lo"]-tape["hi"])
    edges = [tuple(e) for e in transport.geometry.chart(info["faces"]).edges]
    theta = np.zeros(len(z))
    for a, b in transport.face(info, 0):
        e = tuple(sorted(set(info["faces"][a]) & set(info["faces"][b])))
        theta += (1 if a < b else -1) * z[:, edges.index(e)]
    np.testing.assert_allclose(q, np.exp(5j*theta), atol=4e-14, rtol=0)
    assert transport.link_score(info, tape)["first"] > 1e-4
