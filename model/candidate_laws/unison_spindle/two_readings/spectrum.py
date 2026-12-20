"""Check stationarity and frequency order on the calibrated eight-report averages."""

import numpy as np
from scipy.stats import norm


def lags(impulse):
    """Write the Toeplitz quadratic form as a linear function of the reported lags."""
    half = np.correlate(impulse, impulse, mode='full')[len(impulse)-1:]
    return np.r_[half[0], 2*half[1:]]


CHECKS = {
    'square': (lags([-3, 7, -5, -1, 4, 0, -3, 2]), [1., 0.]),
    'fourth': (lags([3, -5, 1, 4, -4, -1, 5, -3]), [0., 1.]),
    'trace': (lags([16, -28, 8, 23, -23, -8, 28, -16]), [1., 1.]),
    'order_one': (np.eye(8)[1], [1., -1.]),
    'order_seven': (np.array([0, 3003, 2002, 1001, 364, 91, 14, 1]), [1., -1.]),
}


def contributions(w, y):
    """Keep the original centre for both factors in each start's contribution."""
    n = len(y)
    design = w[::3].reshape(2, n, -1)*n
    readings = (y-y.mean(axis=0)).reshape(n, len(y[0]), -1)
    return np.einsum('anr,ntr->nta', design, readings)


def leave_one(u):
    """Recenter both columns on the remaining n-1 settings."""
    n = len(u)
    if n < 2:
        raise ValueError('need at least two settings')
    return (u.sum(axis=0)-n/(n-1)*u)/(n-1)


def analyse(w, y, cov, values):
    u = contributions(w, y)
    np.testing.assert_allclose(u.mean(axis=0), values[:, ::3], atol=1.e-11, rtol=0.)
    deleted = leave_one(u)
    tests = {}
    for name, (h, v) in CHECKS.items():
        h = h/np.linalg.norm(h)
        projection = float(h@values[:, ::3]@v)
        se = float(np.sqrt(v@cov[::3, ::3]@v))
        estimates = h@deleted@v
        jack = float(np.std(estimates)*np.sqrt(len(u)-1))
        score = projection/se
        tests[name] = dict(projection=projection, meter_se=se, jackknife=jack,
                           score=score, tail=float(norm.cdf(score)))
    return tests
