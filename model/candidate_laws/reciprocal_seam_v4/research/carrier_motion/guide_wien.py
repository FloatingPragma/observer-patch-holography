"""Finite signed responses and paired sideband temperature calibration."""

import json
from math import log, pi

import numpy as np
from scipy.linalg import toeplitz
from scipy.optimize import brentq

from . import cut_clock as clock
from .registration import HERE, digest

SOURCE = clock.INPUT
MAN = clock.MANIFEST


def signs():
    blob = json.loads(SOURCE.read_bytes())
    assert (
        digest(SOURCE)
        == "8eee9a839cc0c5042685120ed0edc0505420fdc1838c859ab0860c1dad9f4977"
    )
    assert (
        digest(MAN)
        == blob["manifest_sha256"]
        == "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
    )
    assert blob["first_taps"]["A"] == 1542 and blob["writes_per_sweep"] == 2
    a = np.asarray([x["AA"] for x in blob["probabilities"]]) * 2 - 1
    z = a[:, :, :, 0] + 1j * a[:, :, :, 1]
    even = (z[:, 0, 0] + z[:, 1, 0]) / np.sqrt(2)
    difference = (z[:, 0, 1] + z[:, 1, 1] - z[:, 2, 1] - z[:, 3, 1]) / 2
    return even, difference


def lines(w, n, method, order=48, split=0.5):
    h = n + 0.5
    k = np.arange(1, n + 1)
    z = k / h
    u = np.arctanh(z) / pi
    if method == "uniform":
        u = z / pi
    if method in ("uniform", "point"):
        return u, pi * h * w[k], pi * h * w[0].real / 2
    m = int(n * split)
    # Exact change of variables in each outer half-open sample cell.
    # Integrate y from y0 to y1 with the last upper limit truncated at y0+40.
    a = -np.log1p(-(k[m:] - 0.5) / h)
    b = np.r_[a[1:], a[-1] + 40]
    nodes, weights = np.polynomial.legendre.leggauss(order)
    y = (a + b)[:, None] / 2 + (b - a)[:, None] * nodes / 2
    phase = (y + np.log(2 - np.exp(-y))) / (2 * pi)
    weights = np.exp(-y) * (b - a)[:, None] * weights * h / 2
    return (
        np.r_[u[:m], phase.ravel()],
        pi * h * np.r_[w[1 : m + 1], (w[m + 1 : n + 1, None] * weights).ravel()],
        pi * h * w[0].real / 2,
    )


def measure(w, n, method="integral", order=48, split=0.5, details=False):
    u, v, b = lines(w, n, method, order, split)
    step = (
        np.arctanh(1 / (n + 0.5)) / pi if method != "uniform" else 1 / (pi * (n + 0.5))
    )

    def signal(x, der=0):
        # d/dx of Re(W exp(-ixu)) gives u Im(W exp(-ixu)).
        z = u * x + der * pi / 2
        return float(
            (b if der == 0 else 0)
            + np.sum((v.real * np.cos(z) + v.imag * np.sin(z)) * u**der)
        )

    def current(x, jac):
        return ((2 * np.sin(x * step / 2) / step) ** 2 * x**jac) * signal(x)

    def slope(x, jac):
        return signal(x, 1) + (step / np.tan(x * step / 2) + jac / x) * signal(x)

    modes = [1, 2, 3, 4, 5, 6, 7, 8]
    minus = np.array([signal(x) for x in modes])
    plus = np.array([signal(-x) for x in modes])
    balance = [
        log(a / b) / x if min(a, b) > 0 else None
        for x, a, b in zip(modes, plus, minus, strict=True)
    ]
    meter = {"emission": minus.tolist(), "absorption": plus.tolist(), "beta": balance}
    freq = np.linspace(0, 8, 161)
    raw = np.array([signal(x) for x in freq])
    result = []
    for jac in (0, 2):
        seq = (2 * np.sin(freq * step / 2) / step) ** 2 * freq**jac * raw
        i = np.argmax(seq)
        if 0 < i < len(freq) - 1:
            a, c = freq[i - 1], freq[i + 1]
            peak = brentq(slope, a, c, args=(jac,), xtol=1e-11)
        else:
            peak = float(freq[i])
        result.append(float(peak))
    meter.update(
        peak=result,
        thermometer_peaks=[x * balance[0] for x in result]
        if balance[0] and balance[0] > 0
        else None,
        direct_max=float(freq[raw.argmax()]),
        min_signed=float(raw.min()),
    )
    if details:
        meter["outside_band"] = [float(current(24, 2)), float(current(50, 0))]
        meter["peak_height"] = [float(current(x, 2 * i)) for i, x in enumerate(result)]
        meter["curves"] = {
            "x": freq.tolist(),
            "ordered": raw.tolist(),
            "rate": (raw * (2 * np.sin(freq * step / 2) / step) ** 2).tolist(),
        }
        meter["slope_factors"] = []
        for i, x in enumerate(result):
            jac = i * 2
            fp = step / np.tan(x * step / 2) + jac / x
            curvature = (
                signal(x, 2)
                + fp * signal(x, 1)
                - (step**2 / (2 * np.sin(x * step / 2) ** 2) + jac / x**2) * signal(x)
            )
            meter["slope_factors"].append([fp, curvature])
    return meter


def error(e, d, n):
    # Absolute allowance per signed probability, deterministic sensitivity only.
    a = 1.0e-12
    de = 4 * a
    dd = 4 * np.sqrt(2) * a
    dw = abs(e[: n + 1]) * dd + abs(d[: n + 1]) * de + de * dd
    h = n + 0.5
    # Integrating the signed detector never increases its zero-order amplitude.
    delta = pi * h * (sum(dw[1:]) + dw[0] / 2)
    md = (40 + np.log(2 * h)) / (2 * pi)
    return dict(probability=a, reading=delta, derivative=md * delta)


def collect():
    e, d = signs()
    w = e * d
    out = {
        "source": digest(SOURCE),
        "manifest": digest(MAN),
        "support": len(w),
        "interval": {},
        "controls": {},
        "quadrature": {},
        "split": {},
        "error": error(e, d, 768),
    }
    for n in [96, 192, 384, 768]:
        out["interval"][n] = {
            key: measure(w, n, key, details=(n == 768 and key == "integral"))
            for key in ["integral", "point"]
        }
    for key, ww in [
        ("uniform", w),
        ("reflected", w.conj()),
        ("EE", e**2),
        ("DD", d**2),
        ("unoriented", w.real),
    ]:
        out["controls"][key] = measure(
            ww, 768, "uniform" if key == "uniform" else "integral"
        )
    for o in (24, 72):
        out["quadrature"][o] = measure(w, 768, order=o)["peak"]
    for p in (0.25, 0.75):
        out["split"][p] = measure(w, 768, split=p)["peak"]
    # Unit calibration and continuum predictions follow the detector reads.
    out["finite"] = {n: finite(w, n) for n in [96, 192, 384, 768]}
    h_si, k_si, c_si = 6.62607015e-34, 1.380649e-23, 299792458

    def to_si(peaks):
        a, b = peaks
        return dict(
            hz_per_kelvin=a * k_si / h_si, metre_kelvin=h_si * c_si / (b * k_si)
        )

    root = [brentq(lambda t, j=j: j * (-np.expm1(-t)) - t, 0.001, j) for j in (3, 5)]
    out["units"] = {
        "limiting_peaks": root,
        "limit": to_si(root),
        "calibrated_768": to_si(out["interval"][768]["integral"]["thermometer_peaks"]),
        "finite_768": to_si([r["peak"] for r in out["finite"][768]["apertures"]["2"]]),
    }
    return out


def finite(w, n):
    """Individual modular lines from the ordered observations. No logit clock labels."""
    c = clock.Clock(w, n)
    t = -c.log
    b = c.u.conj().T @ c.s
    # Measure the displacement of a centred ramp per unit modular time.
    k = np.arange(n) - (n - 1) / 2
    window = 1 - (2 * k / n) ** 2
    moved = c.u @ (-1j * t * (b @ (k * window)))
    vel = abs(moved[n // 2].real)
    positive = t > 0
    assert np.count_nonzero(positive) == n // 2
    x = t[positive]
    widths = np.gradient(t)[positive]
    # Read the negative order using the conjugate line's weight.
    # 't' is an eigenvalue of -log Delta on this span. Conjugation swaps the signs.
    low = np.arange(n // 2 - 1, -1, -1)
    # C in the whitened basis directly, avoiding the use of a thermal occupation.
    basis = c.u[:, low]
    intensity = np.real(np.sum(basis.conj() * (toeplitz(w[:n]) @ basis), axis=0))
    assert np.all(intensity > 0)
    line = b[low, :] * np.exp(1j * x[:, None] * k[None, :] / vel)
    rate = (n * np.sin(x / n)) ** 2
    apertures = {}
    for p in [0.5, 1, 2, 3, 4]:
        y = intensity * abs(line @ (window**p)) ** 2 / widths
        rows = []
        for q in [0, 2]:
            curve = rate * y * x**q
            i = int(curve.argmax())
            j = int(np.argmax(np.where(x <= 8.0, curve, 0)))
            rows.append(
                dict(
                    peak=float(x[i]),
                    band_peak=float(x[j]),
                    end=bool(i == len(x) - 1),
                    spacing=float(widths[i]),
                    relative_margin=float(1 - np.partition(curve, -2)[-2] / curve[i]),
                )
            )
        apertures[str(p)] = rows
    return dict(
        central_speed=float(vel),
        gap=float(c.gap),
        largest_frequency=float(x[-1]),
        apertures=apertures,
    )


if __name__ == "__main__":
    (HERE / "guide_wien.json").write_text(
        json.dumps(collect(), indent=1, allow_nan=False) + "\n"
    )
