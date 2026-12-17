"""Integrated response from all finite lines and from delayed guide signs."""

import json
from math import comb, pi

import numpy as np
from scipy.linalg import toeplitz

from . import guide_wien as wien

SIZES = (96, 192, 384, 768)


def continuation(n):
    """Longer mathematical paths, used only beyond the sign comparison."""
    w = [1.0, -0.25 - 0.5j]
    for j in range(1, n // 2):
        b = comb(2 * j, j) / 4**j
        w.extend((-(b**2) / (4 * j - 2), -(b**2) / (4 * j + 4)))
    return np.asarray(w)


def all_lines(w, n):
    """One gain from the two orders. Sum masses with no bin width correction."""
    c = wien.clock.Clock(w, n)
    t = -c.log
    x = t[t > 0]
    assert len(x) == n // 2
    dx = np.gradient(t)[t > 0]
    low = np.arange(n // 2 - 1, -1, -1)
    assert np.max(np.abs(t[low] + x)) < 1e-6
    q = c.u[:, low]
    C = toeplitz(w[:n])
    weak, strong = (np.sum(q.conj() * (a @ q), axis=0).real for a in (C, C.T))
    assert np.all(weak > 0) and np.all(strong > weak)

    k = np.arange(n) - (n - 1) / 2
    g = 1 - (2 * k / n) ** 2
    b = c.u.conj().T @ c.s
    speed = abs((c.u @ (-1j * t * (b @ (k * g))))[n // 2].real)
    rate = (n * np.sin(x / n)) ** 2
    ref = (x >= 0.5) & (x <= 1.5)

    def detector(phase):
        proj = (
            abs((b[low, :] * np.exp(1j * x[:, None] * phase[None, :])) @ (g * g)) ** 2
        )
        L, B = proj * weak, proj * strong
        gain = (B - L)[ref].sum() / (x[ref] @ dx[ref])
        area = L * rate / gain
        return dict(
            gain=float(gain),
            smooth_gain=float(
                (B - L) @ (15 / 8 * np.maximum(1 - 4 * (x - 1) ** 2, 0) ** 2)
            ),
            raw=float(L @ rate),
            total=float(area.sum()),
            above_eight=float(area[x > 8].sum() / area.sum()),
            last_gain_ratio=float((B[-1] - L[-1]) / (gain * x[-1] * dx[-1])),
            no_rate=float(L.sum() / gain),
        )

    return dict(
        count=len(x),
        min_gap_from_endpoint=float(c.gap),
        interval=detector(np.arctanh(2 * k / n) / pi),
        ramp=detector(k / speed),
        flat=detector(0 * k),
    )


def delayed(w, h, den=8, clock="interval", average=True):
    """Return the constant, half the quadratic and minus the quartic coefficient."""
    assert h % den == 0 and den > 6
    n = np.arange(1, 7) * (h // den)
    t = n / h
    u = (t if clock == "uniform" else np.arctanh(t)) / pi
    g = 1 - t * t if clock == "interval" else 1.0
    a = -2 * w[1].imag
    p = w.real
    raw = p[n]
    if average:
        raw = raw / 2 + (9 * (p[n - 1] + p[n + 1]) - p[n - 3] - p[n + 3]) / 32
    y = pi**3 * h**2 * u**2 * g * raw / a
    z = np.linalg.solve(np.vander(u * u, 6, increasing=True), y)
    return np.array([z[0], z[1] / 2, -z[2]])


def extrapolate(rows):
    a, b, c = rows
    return (a - 20 * b + 64 * c) / 45


def collect():
    e, d = wien.signs()
    w = e * d
    raw = [delayed(w, n) for n in SIZES]

    def control(v, **kwargs):
        return extrapolate([delayed(v, n, **kwargs) for n in SIZES[1:]]).tolist()

    return dict(
        manifest=wien.digest(wien.MAN),
        source=wien.digest(wien.SOURCE),
        local_writes_per_sweep=2,
        taps=[1542, 1543, 1544, 1545],
        finite={n: all_lines(w, n) for n in SIZES},
        binomial_extension={"1536": all_lines(continuation(1536), 1536)},
        delayed=dict(
            fields=["constant", "zeroth", "total"],
            raw={n: v.tolist() for n, v in zip(SIZES, raw, strict=True)},
            triples={
                n: extrapolate(raw[j : j + 3]).tolist() for j, n in enumerate(SIZES[2:])
            },
            controls=dict(
                fixed=control(w, clock="fixed"),
                uniform=control(w, clock="uniform"),
                den16=control(w, den=16),
                even_only=control(w, average=False),
                reversed=control(w.conj()),
                EE=control(e * e),
                DD=control(d * d),
            ),
        ),
    )


if __name__ == "__main__":
    (wien.HERE / "guide_power.json").write_text(
        json.dumps(collect(), indent=2, allow_nan=False) + "\n"
    )
