"""Infer a conditional two-level response from sign, questions, approvals and one bit."""

from functools import lru_cache

import numpy as np
from scipy.optimize import minimize
from scipy.special import expit, logit


def estimate(data):
    """Two binomials with shared rates, independent mixing fractions by sign."""
    s, n, k, _ = data.T
    i = (s < 0).astype(int)
    # Group trials for fitting, without conditioning on a final answer.
    cells, freq = np.unique(np.stack([i, n, k], axis=1), axis=0, return_counts=True)
    i, n, k = cells.T
    freq = freq / freq.sum()

    def loss(theta):
        p, q = expit(theta[:2])
        w = expit(theta[2:][i])
        a = np.log1p(-w) + k * np.log(p) + (n - k) * np.log1p(-p)
        b = np.log(w) + k * np.log(q) + (n - k) * np.log1p(-q)
        total = np.logaddexp(a, b)
        post = np.exp(b - total)
        grad = np.r_[
            freq @ ((1 - post) * (k - n * p)),
            freq @ (post * (k - n * q)),
            np.bincount(i, freq * (post - w), minlength=2),
        ]
        return -freq @ total, -grad

    # Starting points use only the count distribution.
    centre = np.median(k / n)
    trials = []
    for gap, weight in ((0.35, 0.5), (0.7, 0.25), (0.7, 0.75), (1.6, 0.5)):
        start = logit(centre) + gap * np.array([-1, 1])
        sol = minimize(
            loss,
            np.r_[start, logit([weight, weight])],
            jac=True,
            method="L-BFGS-B",
            bounds=[(-14, 14)] * 4,
            options={"ftol": 1e-14, "gtol": 1e-9},
        )
        if np.max(abs(sol.jac)) < 1e-5:
            trials.append(sol)
    if not trials:
        raise ArithmeticError("Count mixture did not converge")
    rates = expit(min(trials, key=lambda t: t.fun).x)
    if rates[0] > rates[1]:
        rates = np.r_[rates[1], rates[0], 1 - rates[2:]]
    return rates


def posterior(data, rates):
    s, n, k, _ = data.T
    p, q = rates[:2]
    log_odds = logit(rates[2:][(s < 0).astype(int)])
    return expit(log_odds + k * np.log(q / p) + (n - k) * np.log((1 - q) / (1 - p)))


def project(x):
    """Clip the two eigenvalues of each binary effect to [0,1]."""
    a = x[..., 0]
    v = x[..., 1:]
    radius = np.sqrt(np.sum(v * v, axis=-1))
    high = np.clip(a + radius, 0, 1)
    low = np.clip(a - radius, 0, 1)
    out = np.empty_like(x)
    out[..., 0] = (high + low) / 2
    out[..., 1:] = v * ((high - low) / (2 * np.maximum(radius, 1e-30)))[..., None]
    return out


def statistics(data, rates, axis):
    """Fourier coefficients of each sign's squared prediction error."""
    s, n, k, y = data.T
    age = {"ready": k, "question": n}[axis]
    w = posterior(data, rates)
    z = 2 * w - 1
    r = 2 * np.sqrt(w * (1 - w))
    values = np.stack([z, z * z, r, r * z, r * r, r * y, y, z * y, np.ones_like(z)], 1)
    table = np.zeros((2, 101, values.shape[1]))
    np.add.at(table, ((s < 0).astype(int), age), values)
    return table / len(data)


@lru_cache(maxsize=4)
def waves(count):
    return np.linspace(0, np.pi, count + 1)


def normal(table, omega):
    a = omega[:, None] * np.arange(101)
    c = np.cos(a)
    s = np.sin(a)
    # The design row is [1,z,r cos,r sin].
    total = table.sum(1)
    g = np.zeros((len(a), 2, 4, 4))
    b = np.zeros((len(a), 2, 4))
    g[:, :, 0, 0] = total[:, 8]
    g[:, :, 1, 1] = total[:, 1]
    g[:, :, 0, 1] = g[:, :, 1, 0] = total[:, 0]
    g[:, :, 2, 2] = (c * c) @ table[:, :, 4].T
    g[:, :, 3, 3] = total[:, 4] - g[:, :, 2, 2]
    g[:, :, 2, 3] = g[:, :, 3, 2] = (s * c) @ table[:, :, 4].T
    for j, trig in enumerate((c, s), 2):
        g[:, :, 0, j] = g[:, :, j, 0] = trig @ table[:, :, 2].T
        g[:, :, 1, j] = g[:, :, j, 1] = trig @ table[:, :, 3].T
        b[:, :, j] = trig @ table[:, :, 5].T
    b[:, :, 0] = total[:, 6]
    b[:, :, 1] = total[:, 7]
    return g, b, total[:, 6]


def fit_grid(table, omega, iterations=100):
    """Accelerated projected least squares. Also bound each fixed-grid optimum."""
    g, b, c = normal(table, omega)
    limit = 2 * table[:, :, 8].sum(1)[None, :, None]

    def mv(q):
        return np.einsum("...ij,...j->...i", g, q)

    x = np.zeros_like(b)
    x[:, :, 0] = 0.5
    v = x
    for j in range(iterations):
        y = project(v + (b - mv(v)) / limit)
        v = y + (j / (j + 3)) * (y - x)
        x = y
    grad = 2 * (mv(x) - b)
    # Minimum linearized loss on 0 <= E <= I, using the dual eigenvalues.
    rad = np.linalg.norm(grad[:, :, 1:], axis=-1)
    linear = (
        np.minimum(grad[:, :, 0] + rad, 0) + np.minimum(grad[:, :, 0] - rad, 0)
    ) / 2
    gap = np.sum(grad * x, axis=-1) - linear
    loss = c + np.sum(x * (mv(x) - 2 * b), axis=-1)
    return loss.sum(1), x, np.maximum(0, gap.sum(1))


def fit(data, rates, axis, grid=1024, steps=110):
    table = statistics(data, rates, axis)
    omega = waves(grid)
    loss, x, gap = fit_grid(table, omega, steps)
    i = int(loss.argmin())
    baseline, e0, g0 = fit_grid(table, np.zeros(1), steps * 9)
    delta = np.pi / grid
    fine = np.linspace(max(0, omega[i] - delta), min(np.pi, omega[i] + delta), 81)
    err, effect, resid = fit_grid(table, fine, steps * 2)
    j = int(err.argmin())
    return dict(
        angle=float(fine[j]),
        coefficients=effect[j].tolist(),
        error=float(err[j]),
        gap=float(resid[j]),
        grid_min=float(np.min(loss - gap)),
        zero=dict(
            angle=0.0,
            coefficients=e0[0].tolist(),
            error=float(baseline[0]),
            gap=float(g0[0]),
        ),
    )


def probabilities(data, rates, axis, spec):
    s, n, k, _ = data.T
    w = posterior(data, rates)
    t = spec["angle"] * {"ready": k, "question": n}[axis]
    r = 2 * np.sqrt(w * (1 - w))
    d = np.stack([np.ones_like(w), 2 * w - 1, r * np.cos(t), r * np.sin(t)], axis=1)
    c = np.asarray(spec["coefficients"])[(s < 0).astype(int)]
    return np.sum(c * d, axis=1)


def run(data):
    hold = np.arange(len(data)) // 2 % 4 == 3
    result = {}
    for name, panel in (("train", data[~hold]), ("full", data)):
        rates = estimate(panel)
        fits = {axis: fit(panel, rates, axis) for axis in ("ready", "question")}
        result[name] = dict(
            rates=rates.tolist(), split=float(np.log(rates[1] / rates[0])), fits=fits
        )
    test = data[hold]
    s, _, _, y = test.T
    trained = result["train"]
    rates = np.array(trained["rates"])
    fits = trained["fits"]

    def score(axis, spec):
        p = probabilities(test, rates, axis, spec)
        # Hedge every fitted predictor with 1% fair noise for scoring only.
        p = 0.99 * p + 0.005
        values = np.log(np.where(y, p, 1 - p))
        return [float(values[s == sign].sum()) for sign in (1, -1)]

    result["held"] = {axis: score(axis, fits[axis]) for axis in fits}
    result["held"]["zero"] = score("ready", fits["ready"]["zero"])
    return result
