"""Closed optical expansion from recorded interval means, including finite bins."""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, least_squares


def rms(x):
    return float(np.sqrt(np.mean(np.square(x))))


def project(g, du):
    """Cosine and sine through the endpoint means. Learn the norm as well."""
    u = np.arange(len(g)) * du
    h = du / 2
    if not (0 < u[-1] < np.pi and min(g) > 0):
        raise ValueError("need a positive calibration spanning less than pi")
    basis = np.column_stack([np.cos(u), np.sin(u)])
    ends = basis[[0, -1]]
    end_g = np.array([g[0], g[-1]])
    inverse = 1 / np.sqrt(1 - abs(np.cos(u[-1])))
    lip = np.sqrt(2) * np.sin(h) * inverse
    if lip >= 1:
        raise ValueError("insufficient span")

    def coeff(L):
        values = L * np.sin(h) / np.tanh(L * h / end_g) if L else np.sin(h) / h * end_g
        return np.linalg.solve(ends, values)

    L = brentq(
        lambda x: x - np.linalg.norm(coeff(x)),
        0,
        2 * np.linalg.norm(coeff(0)) / (1 - lip),
        xtol=1e-14,
    )
    v = coeff(L)
    r = basis @ v
    if np.any(r <= L * np.sin(h)):
        raise ValueError("a fitted pole intersects a bin")
    return L, v, r, L * h / np.arctanh(L * np.sin(h) / r), inverse / (1 - lip)


def test(g, err, du):
    L, v, r, predicted, amp = project(g, du)
    h = du / 2
    mid = L * np.sin(h) / np.tanh(L * h / g)
    # Allow both propagation of endpoint errors and the L in the bin correction.
    delta = amp * np.linalg.norm(err[[0, -1]]) + 1e-11
    bound = err + (1 + np.sin(h)) * delta
    defect = mid - r
    ii = slice(1, -1)
    held = defect[ii]
    unsafe = bound[ii]
    n = len(g)
    x = np.linspace(0, 1, n)
    tr = [0, n // 2, n - 1]
    mask = np.ones(n, bool)
    mask[tr] = False
    linear = g[0] + (g[-1] - g[0]) * x
    quadratic = np.polyval(np.polyfit(x[tr], g[tr], 2), x)
    return dict(
        norm=float(L),
        norm_error=float(delta),
        coefficients=v.tolist(),
        predicted=predicted.tolist(),
        midpoint_delta=defect.tolist(),
        held=n - 2,
        max_midpoint_error=float(max(unsafe)),
        incompatible=int(np.sum(abs(held) > unsafe)),
        above=int(np.sum(held > unsafe)),
        below=int(np.sum(held < -unsafe)),
        max_fractional_error=float(np.max(abs(predicted / g - 1)[ii])),
        rms=rms(predicted[ii] - g[ii]),
        equal_holdout_rms=dict(
            cosine=rms((predicted - g)[mask]),
            quadratic=rms((quadratic - g)[mask]),
            linear=rms((linear - g)[mask]),
            constant=rms(g[mask] - g[tr].mean()),
        ),
    )


def dust(g, du):
    """Three bins train the central r, its derivative and the signed dust term."""
    n = len(g)
    i = n // 2
    x = du * (np.arange(n + 1) - i - 0.5)
    tr = np.array([0, i, n - 1])
    mask = np.ones(n, bool)
    mask[tr] = False

    def flow(y):
        r0, v, e = y

        def ode(_, state):
            r, slope, area = state
            return slope, 6 * e * r * r - r, 1 / max(r, 0.02)

        pieces = []
        for grid in (x[: i + 1][::-1], x[i + 1 :]):
            res = solve_ivp(
                ode,
                (0, grid[-1]),
                (r0, v, 0.0),
                method="DOP853",
                t_eval=grid,
                rtol=2e-11,
                atol=2e-13,
            )
            if not res.success:
                raise ValueError("shooting failed")
            pieces.append(res.y)
        all_y = np.hstack((pieces[0][:, ::-1], pieces[1]))
        return du / np.diff(all_y[2]), min(all_y[0])

    # Local differences give a starting point, using training bins only.
    lo, hi = i * du, (n - 1 - i) * du
    deriv = (g[-1] - g[0]) / (hi + lo)
    second = 2 * ((g[-1] - g[i]) / hi - (g[i] - g[0]) / lo) / (lo + hi)
    e0 = (second + g[i]) / (6 * g[i] ** 2)
    fit = least_squares(
        lambda y: (flow(y)[0] - g)[tr],
        [g[i], deriv, e0],
        gtol=1e-11,
        ftol=1e-11,
        xtol=1e-11,
    )
    predicted, low = flow(fit.x)
    if not fit.success or low <= 0.02 or max(abs(fit.fun)) > 1e-8:
        raise ValueError("unresolved calibration")
    r, v, e = fit.x
    return dict(
        training=(tr + 1).tolist(),
        r=float(r),
        v=float(v),
        E=float(e),
        K=float(v * v + r * r - 4 * e * r**3),
        rms=rms((predicted - g)[mask]),
        max_error=float(max(abs((predicted - g)[mask]))),
        predicted=predicted.tolist(),
    )


def uncertain(m2, err2, delta, optical):
    """Bound the midpoint identity allowing a common unknown optical step."""
    # The spatial stencil is fixed. Correct the pin mass shift along with the step.
    d = optical["du"]
    low, high = optical["interval"]

    def gain(m, width):
        return ((m + 0.25) * (delta / width) ** 2 - 0.25) ** (-0.5)

    g = gain(m2, d)
    upper = gain(m2 - err2, high)
    lower = gain(m2 + err2, low)
    # Include the integration allowance for all calibrated runs.
    err = np.maximum(upper - g, g - lower) + 1e-7
    L, v, r, predicted, _ = project(g, d)
    width = max(high - d, d - low)
    t = np.arange(len(g)) * width
    span = (len(g) - 1) * np.array([low, high])
    if min(span) <= 0 or max(span) >= np.pi:
        raise ValueError("uncertain span")
    inverse = 1 / np.sqrt(1 - max(abs(np.cos(span))))
    h = high / 2
    lip = np.sqrt(2) * np.sin(h) * inverse
    if lip >= 1:
        raise ValueError("poor conditioning")
    # f(L,g,h) = g sinc(h) phi(Lh/g), phi=x coth x, 0<phi'<1.
    shift = err + width / 2 * (L + h * (upper + L * h) / 3)
    v_bound = (inverse / (1 - lip)) * (
        np.linalg.norm(shift[[0, -1]]) + L * t[-1]
    ) + 1e-11
    defect = L * np.sin(d / 2) / np.tanh(L * d / 2 / g) - r
    tol = shift + L * t + (1 + np.sin(h)) * v_bound
    return dict(
        norm=float(L),
        norm_error=float(v_bound),
        max_allowance=float(max(tol)),
        above=int(sum(defect[1:-1] > tol[1:-1])),
        below=int(sum(defect[1:-1] < -tol[1:-1])),
        max_held_surplus=float(max((abs(defect) - tol)[1:-1])),
        rms=rms((predicted - g)[1:-1]),
    )
