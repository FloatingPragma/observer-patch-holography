"""Independent impulse-boundary, delay and nonlinear controls."""

from fractions import Fraction as Q
import json
import numpy as np
from scipy.special import gammaln
from . import read as r


def test_receipt():
    assert r.run() == json.loads((r.HERE / "readings.json").read_text())


def test_force_boundary():
    p, C, A = r.one.pump.chart()
    C = np.asarray(C, float)
    A = np.array(A.diagonal(), float).ravel()
    x = C[:, 0] - C[:, 1]
    b = np.zeros(len(A))
    rows = r.aperture()
    for _ in range(15):
        b -= C.T @ x / (3 * A)
        x = x + C @ b / 3
        np.testing.assert_allclose(x[rows["exit_seams"]], 0, atol=1.0e-10)
        np.testing.assert_allclose(b[2:], 0, atol=1.0e-10)
    # One additional active measurement at a shared face sees the excess.
    assert qmean(C[:, 0] - C[:, 1]) == Q(6498, 5)
    assert qmean(C[:, 2]) == 0


def qmean(c):
    _, C, _ = r.one.pump.chart()
    d = np.asarray(C[:, 0] - C[:, 1], float).ravel()
    return Q(int(c @ d) ** 2, 144) * Q(6498, 5)


def test_polynomial_readout():
    # No trig or detector phases. Evaluate an eighth-degree electric
    # readout on the zero-electric launch ticket by integer recursion.
    p = r.polynomial()
    # At j=0,1 electric X=0,-38. Then 3^j X_j follows a two-step rule.
    y = [0, -114]
    while len(y) <= len(p):
        y.append(4 * y[-1] - 9 * y[-2])

    def avg(i):
        return sum(
            p[j] * (y[i + j] * 3 ** (len(p) - j - i)) ** 8 for j in range(len(p))
        )

    assert avg(0) == avg(1) > 0
    assert y[1] != 0


def test_bounded_readers():
    # Direct Fock construction on one signed ticket, with the actual
    # rounded probabilities. The certificate itself uses no truncation.
    theta = np.arccos(2 / 3)
    k = 722 / np.sqrt(5)
    n = np.arange(800)
    root = np.exp((n * np.log(k) - k - gammaln(n + 1)) / 2)
    assert abs(root @ root - 1) < 1.0e-12
    m = np.arange(253)
    w = np.array(r.waits(), float) / float(r.TICKETS)
    g = np.exp(1j * theta * np.outer(n, m)) @ w
    g[1::2] = 0
    assert max(abs(g[1:254])) < 1.0e-11
    assert abs(g[254]) > 0.95
    bands = np.correlate(root, root, mode="full")[len(n) - 1 :]
    assert sum(bands[1:] * abs(g[1:])) < 6.3e-11
