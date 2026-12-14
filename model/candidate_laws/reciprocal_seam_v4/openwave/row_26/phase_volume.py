"""Dispersive phase comparison. Native local calibration and synthetic surveys."""

from hashlib import sha256
import json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq
from . import mechanical_wall, six_radii
from ..row_27 import cell_current, dispersion_survey as survey

OUT = Path(__file__).with_suffix(".json")
PITCH = np.pi * np.array([1 / 8, 1 / 4, 1 / 2, 2 / 3, 1 / 3])


def pitch(y):
    if np.any((y <= 0) | (y >= np.pi / 2)):
        raise ValueError("outside the calibrated branch")
    return np.arccos(2 * np.cos(y) - 1)


def interval(w, a, s):
    return np.diff(pitch(a * w + s))


def _ratios(x, u, t):
    """Consecutive width ratios, with boundary values used only for bracketing."""
    top = np.pi / 2
    if t == 0:
        d = np.diff(x)
    elif u == top:
        q = np.sqrt(1 - t * x)
        d = np.diff(x) / (q[:-1] + q[1:])
    else:
        # ψ(y)/2 has sine √2 sin(y/2) and cosine √cos(y). Compute
        # sin of the half-gap by rationalizing the difference of products.
        span = (top - u) * t
        y = u + span * x
        sine = np.sqrt(2) * np.sin(y / 2)
        cosine = np.sqrt(np.sin((top - u) * (1 - t * x)))
        num = 2 * np.sin((y[1:] + y[:-1]) / 2) * np.sin(span * np.diff(x) / 2)
        den = sine[1:] * cosine[:-1] + sine[:-1] * cosine[1:]
        d = np.arcsin(np.clip(num / den, 0, 1))
    return d[1:] / d[:-1]


def _bracket(w, h):
    """Bracket the fractional span at fixed lower frequency, then the frequency."""
    x = (w - w[0]) / (w[-1] - w[0])
    top = np.pi / 2
    target = h[1:] / h[:-1]

    def first(u, t):
        return _ratios(x, u, t)[0] - target[0]

    def root(fun, lo, hi):
        return brentq(fun, lo, hi, xtol=2e-15)

    failure = "no resolved solution on the tested band"
    if first(0, 0) >= 0 or first(top, 1) <= 0:
        raise ValueError(failure)
    limited = first(0, 1) <= 0
    low = root(lambda u: first(u, 1), 0, top) if limited else 0.0

    def span(u):
        if limited and u == low:
            return 1.0
        return root(lambda t: first(u, t), 0, 1)

    def second(u):
        return _ratios(x, u, span(u))[1] - target[1]

    if second(low) * second(top) >= 0:
        raise ValueError(failure)
    u = root(second, low, top)
    t = span(u)
    if not (0 < u < top and 0 < t < 1):
        raise ValueError(failure)
    a = (top - u) * t / (w[-1] - w[0])
    s = u - a * w[0]
    d = interval(w, a, s)
    if min(d) <= 0:
        raise ValueError(failure)
    r = h[0] / d[0]
    if not np.isfinite(r) or np.max(abs(h - r * d)) > 5e-12 * max(h):
        raise ValueError(failure)
    return np.array([r, a, s])


def invert(w, h):
    """Solve for the scale, frequency ratio and shift on the unturned band."""
    w, h = np.asarray(w, float), np.asarray(h, float)
    if (
        w.shape != (4,)
        or h.shape != (3,)
        or not np.all(np.isfinite(h))
        or not np.all(np.isfinite(w))
        or not np.all(np.diff(w) > 0)
        or min(h) <= 0
        or not 0 < w[0] < w[-1] < np.pi / 2
    ):
        raise ValueError("expected three positive bands")
    # Start with reference rate and a radius from the first interval.
    x = np.array([h[0] / interval(w, 1, 0)[0], 1.0, 0.0])
    for _ in range(40):
        r, a, s = x
        u = a * w + s
        d = np.diff(pitch(u))
        err = h - r * d
        if np.linalg.norm(err, np.inf) < 2e-14 * max(h):
            return x
        slope = np.sqrt(1 + 1 / np.cos(u))
        jac = np.column_stack([d, r * np.diff(w * slope), r * np.diff(slope)])
        try:
            step = np.linalg.solve(jac, err)
        except np.linalg.LinAlgError:
            break
        for j in range(32):
            cand = x + step * 2.0 ** (-j)
            k, factor, b = cand
            if (
                k > 0
                and factor > 0
                and factor * w[0] + b > 0
                and factor * w[-1] + b < np.pi / 2
            ):
                if np.linalg.norm(h - k * interval(w, factor, b)) < np.linalg.norm(err):
                    x = cand
                    break
        else:
            break
    return _bracket(w, h)


def calibrate():
    chart = json.loads(mechanical_wall.OUT.read_bytes())["chart"]
    gates = survey.visits(chart)
    d = dict(six_radii.launches())
    data = {}
    for name in ("dephased", "middle", "inner", "even_inner"):
        diff = d[name] - d["dephased"]
        rows = [survey.readings(gates, diff, k) for k in PITCH]
        data[name] = dict(reports=rows, pairs=[survey.invert(r) for r in rows])
    k, w = np.asarray(data["dephased"]["pairs"]).T
    v = np.array(
        [np.mean(cell_current.tomography(gates, p)["positive"]) for p in PITCH]
    )
    assert np.allclose(k, PITCH, rtol=0, atol=1e-10)
    assert np.max(abs(pitch(w) - k)) < 1e-10
    assert np.max(abs(1 / np.sqrt(1 + 1 / np.cos(w)) - v)) < 1e-10
    return chart, data, w, v


def synthetic(w, profile, b=0.37, alpha=0.51, n=24):
    """Compare w[0:4]; predict the w[1] to w[4] fringe and two unused radial bands."""
    nodes, weights = np.polynomial.legendre.leggauss(n)
    # Forward renderer only. The reconstruction does not get the interior node positions.
    x = np.r_[(1 + nodes) / 2, 1.0]
    R, G, F, U = profile
    r = R * x
    g = 1 + G * x**2
    N = np.exp(F * (1 - x * x))
    potential = U * (1 - x**4)
    energy = w + b
    local = (energy[None, :] - potential[:, None]) / N[:, None] - b
    momentum = pitch(local) + alpha
    angular = r[:, None] * momentum
    radial = momentum[:-1] * (R * g[:-1] * weights / 2)[:, None]
    fringe = np.diff(angular[:, :4], axis=1)
    dz = np.diff(radial[:, :4], axis=1)
    recovery = np.array([invert(w[:4], h) for h in fringe])
    rho, a, s = recovery.T
    k = pitch(w[None, :] * a[:, None] + s[:, None])
    widths = np.diff(k[:, :4], axis=1)
    dl = dz[:, 0] / widths[:-1, 0]
    predicted = rho * (k[:, 4] - k[:, 1])
    actual = angular[:, 4] - angular[:, 1]
    V = 4 * np.pi * dl @ rho[:-1] ** 2
    expected = 4 * np.pi * R**3 * (1 / 3 + G / 5)
    tested = [0, n // 2, n - 1, n]
    return dict(
        profile=list(profile),
        offset=b,
        origin=alpha,
        sample_fringe=fringe[tested].tolist(),
        sample_recovered=recovery[tested].tolist(),
        volume=float(V),
        expected=float(expected),
        shape=float(3 * V / (4 * np.pi * rho[-1] ** 3)),
        raw_shape=(3 * (fringe[:-1] ** 2 * dz).sum(axis=0) / fringe[-1] ** 3).tolist(),
        fixed_volume_area_fraction=float(
            4 * np.pi * rho[-1] ** 2 / (36 * np.pi * V**2) ** (1 / 3)
        ),
        held_fringe_error=float(max(abs(predicted - actual))),
        held_radial_error=float(np.max(abs(dl[:, None] * widths[:-1, 1:] - dz[:, 1:]))),
        max_error=np.max(
            abs(
                recovery - np.stack((r, 1 / N, (1 / N - 1) * b - potential / N), axis=1)
            ),
            axis=0,
        ).tolist(),
    )


def read():
    chart, local, w, v = calibrate()
    g = 0.25
    equal = (1 + 3 * g / 5) ** (-1 / 3)
    cases = {
        "reference": (1, 0, 0, 0),
        "clock_only": (1, 0, 0.12, 0),
        "mixed": (1.05, g, 0.09, -0.035),
        "fixed_volume": (equal, g, -0.035, 0.012),
    }
    return dict(
        chart=chart,
        guide_sha256=sha256(mechanical_wall.OUT.read_bytes()).hexdigest(),
        local=local,
        speeds=v.tolist(),
        synthetic={key: synthetic(w, p) for key, p in cases.items()},
        radial_and_tangential_fringe_records_on_v4=None,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(read(), indent=2, allow_nan=False) + "\n")
