"""Forward checks for Tide's backward contrast. Every input gets its own column."""
import numpy as np
import pytest

from .residual import contrast


def _fixture(length):
    # Unequal areas, a cycle and pins make position observations redundant.
    # Noncommuting successive strokes expose ordering and half-step mistakes.
    edges = np.array([[0, 1], [0, 2], [1, 2], [1, 3], [2, 3]])
    area = np.array([.8, 1.2, 1.1, .7])
    weight = np.array([.7, 1.1, 1.3, .9, .5])
    G = (np.eye(4)[edges[:, 0]]-np.eye(4)[edges[:, 1]]) * np.sqrt(weight[:, None]/area)
    share = np.array([[.21, .79, .42, .85], [.68, .09, .45, .77],
                      [.84, .33, .31, .53], [.52, .46, .27, .08],
                      [.36, .88, .49, .24]])[:length]
    return edges, G, .27, share


def _forward(edges, G, m, d):
    """Actual shears and a separate prediction in raw report coordinates.

    Initial x and p and all transfer impulses are free deterministic inputs.
    Every subsequent column is one standardized independent imprecision or
    recoil. No random draws and no inversion of a position meter are needed.
    """
    h = s = 1/3
    T, q = d.shape
    e = len(G)
    B = np.vstack((G, m*np.eye(q)))
    b = len(B)
    deterministic = 2*q + T*e
    width = deterministic + 2*e+q + T*(2*b+2*q)
    unit = np.eye(width)
    x, p = unit[:q].copy(), unit[q:2*q].copy()
    drive = np.stack([G.T @ block for block in np.split(unit[2*q:deterministic], T)])
    lo, hi, pin, rest = np.split(unit[deterministic:], [e, 2*e, 2*e+q])
    opening = np.vstack((G @ x + np.sqrt(2/s)*(lo+hi)/2, m*x+pin/np.sqrt(s)))
    weights = [np.r_[.5*(row[edges[:, 0]]+row[edges[:, 1]]), np.ones(q)] for row in d]
    rates = []
    for t, block in enumerate(np.split(rest, T)):
        left, meter, drift, right = np.split(block, [b, b+q, b+2*q])
        K = B.T @ np.diag(weights[t]) @ B
        p += -h/2 * K @ x + drive[t] + np.sqrt(s/4)*B.T @ left
        rates.append(p + meter/np.sqrt(2*s))
        x += h*d[t, :, None]*p + np.sqrt(s/2)*drift
        p += -h/2 * K @ x + np.sqrt(s/4)*B.T @ right

    # Start from the noisy raw reports and *advance* the gradient and pin.
    # This keeps even a measurement error outside the column space of B.
    predicted = rates[0].copy()
    z = opening.copy()
    for t in range(T-1):
        z += h*B @ (d[t, :, None]*predicted)
        predicted -= h/2 * B.T @ (weights[t][:, None]*z)
        predicted -= h/2 * B.T @ (weights[t+1][:, None]*z)
        predicted += drive[t+1]
    return np.stack(rates), opening, drive, rates[-1]-predicted, deterministic


@pytest.mark.parametrize("length", [2, 5])
def test_forward_coefficients_and_covariance(length):
    edges, G, m, d = _fixture(length)
    r, z, drive, errors, start = _forward(edges, G, m, d)
    q = d.shape[1]
    tests = np.array([[1., .3], [-.6, .4], [.1, .8], [.7, -.25]])
    expected = tests.T @ errors
    # Every pair of incoming quadratures, every drive, and any combination
    # of them cancel, including warm inputs correlated with past readings.
    np.testing.assert_allclose(expected[:, :start], 0., atol=2e-14)
    V = expected[:, start:] @ expected[:, start:].T
    assert np.linalg.eigvalsh(V).min() > 0 and abs(V[0, 1]) > .01
    for j in range(r.shape[-1]):
        value, variance = contrast(edges, G, m, r[:, :, j], z[:-q, j], z[-q:, j],
                                   drive[:, :, j], d, tests)
        np.testing.assert_allclose(value, expected[:, j], atol=2e-14, rtol=2e-14)
        np.testing.assert_allclose(variance, V, atol=2e-13, rtol=2e-14)


def test_warm_start_and_missing_last_transfer():
    edges, G, m, d = _fixture(5)
    r, z, drive, errors, start = _forward(edges, G, m, d)
    q = d.shape[1]
    v = np.cos(np.arange(r.shape[-1]))
    v[:2*q] *= 1000
    inputs = drive @ v
    warm = (r @ v, z[:-q] @ v, z[-q:] @ v)
    baseline, V = contrast(edges, G, m, *warm, inputs, d, np.eye(q))
    np.testing.assert_allclose(baseline, errors[:, start:] @ v[start:], atol=2e-12)
    missing = inputs.copy()
    missing[-1] = 0
    changed, V2 = contrast(edges, G, m, *warm, missing, d, np.eye(q))
    assert np.linalg.norm(inputs[-1]) > .1
    np.testing.assert_allclose(changed-baseline, inputs[-1], atol=2e-12)
    np.testing.assert_array_equal(V, V2)
    # Changing intermediate noisy rate readouts must have no effect.
    alternate = warm[0].copy()
    alternate[1:-1] = np.nan
    x, _ = contrast(edges, G, m, alternate, *warm[1:], inputs, d, np.eye(q))
    np.testing.assert_array_equal(x, baseline)
