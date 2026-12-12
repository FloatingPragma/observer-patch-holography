"""Numerical control on two finite matrix extensions and all 512 number codes."""

import json
from math import sqrt, exp, log
import numpy as np
from . import read as r


def test_replay():
    assert r.run() == json.loads((r.HERE / "readings.json").read_text())


def number(eta, ratio):
    # Recurrence from the generating function of a displaced thermal mode.
    q = np.zeros(512)
    q[0] = (1 - ratio) * exp(-eta * (1 - ratio))
    for n in range(511):
        q[n + 1] = (
            (ratio * (2 * n + 1) + eta * (1 - ratio) ** 2) * q[n]
            - ratio**2 * n * q[n - 1]
        ) / (n + 1)
    assert abs(q.sum() - 1) < 2e-12 and q.min() >= -1e-14
    return q


def test_spectrum_and_counts():
    p, C, A = r.one.pump.chart()
    c = np.array(C, float)
    a = np.array(A.diagonal(), float).ravel()
    j = next(
        i for i, t in enumerate(p["taps"]) if t[0] == 1360241243 and t[3] == 1360241240
    )
    # Two numerical controls on the same local matrix data. No use of
    # these boundary conditions in the all-completions certificate.
    for extra in (False, True):
        g = c / np.sqrt(a)
        if extra:
            g = np.column_stack((g, -c.sum(axis=1) / sqrt(len(c))))
        lam, U = np.linalg.eigh(g.T @ g)
        assert lam.max() < 12
        lam = np.where(lam < 1e-12, 0, lam)
        f = np.sqrt(lam / (1 - lam / 36))
        t = (U[0] ** 2 * f * (1 - lam / 36)).sum()
        modes = (g @ U) / np.sqrt(np.where(lam > 0, lam, 1))
        probes = np.stack([c[:, 0], 5 * np.eye(len(c))[j]])
        H = probes @ modes
        V = (H * f) @ H.T
        assert 2.186 < t < 2.205 and V[0, 1] > 0.3
        scores = []
        for u in (V[0, 0], V[0, 0] - V[0, 1] ** 2 / V[1, 1]):
            assert 16.50 < u < 16.77
            nu = sqrt(u * t) / 6
            ratio = (nu - 1) / (nu + 1)
            cost = -np.log1p(-ratio) - np.arange(512) * log(ratio)
            cost[-1] = -511 * log(ratio)
            blank = number(0, ratio)
            for wait in (0, 1, 4):
                delta = np.zeros_like(blank)
                tickets = []
                for m, n, w in r.one.pump.MIX:
                    x, y = m / 3 + n, -2 * m
                    for _ in range(wait):
                        y -= 2 * x
                        x += y / 3
                    eta = nu * ((6 * x) ** 2 / u + (y - x) ** 2 / t) / 36
                    shift = number(eta, ratio) - blank
                    tickets.append(shift @ cost)
                    delta += float(w) * shift
                if wait == 0:
                    assert tickets[1] - tickets[0] > 17
                K = 722 / sqrt(5)
                rate = nu * (-log(ratio)) * (36 / sqrt(5) / u + sqrt(5) / t) / 4
                assert abs(delta @ cost - K * rate) < 1e-8
                assert 2.46 < rate < 3.91
            scores.append(K * rate)
        assert scores[1] - scores[0] > 0.08
