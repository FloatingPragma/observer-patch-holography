"""Transition thermometry at fixed interval size. The clock and contact are supplied."""

import json
from math import pi

import numpy as np
from scipy.integrate import simpson
from scipy.linalg import matmul_toeplitz

from . import guide_wien as wien

WINDOWS = {"main": (0.8, 4), "second": (1.0, 8)}
GAPS = np.r_[np.arange(321) / 10, -1, -2, -3, -5, -8]


def timing(n, h, p, linear):
    s = (np.arange(n) + 0.5) / n
    r = h * (2 * s - 1) if linear else np.log(s / (1 - s)) / (2 * pi)
    f = np.where(abs(r) < h, np.cos(pi * r / (2 * h)) ** p, 0.0)
    return r, f


def delayed(a):
    """Normalized return for the sum of a profile and its one-sweep image."""
    b = np.r_[a[1].conjugate(), a]
    return (b[2:] + 2 * b[1:-1] + b[:-2]) / (2 + 2 * a[1].real)


def contact(w, r, f, x, strength):
    """Coherent local release and recapture of one pair, for each signed gap."""
    q = -1j * np.sin(strength * f)[:, None] * np.exp(1j * r[:, None] * x[None, :])
    m = -2 * np.sin(strength * f / 2) ** 2
    a = np.ones(len(x), complex)
    b = np.zeros_like(q)
    clicked = np.zeros(len(x))
    for i in np.flatnonzero(f):
        live = w[i:0:-1] @ b[:i] if i else 0j
        b[i] = q[i] * a + m[i] * live
        a = (1 + m[i]) * a - q[i].conj() * live
        # The norm increment remains accurate for rare clicks.
        clicked += abs(b[i]) ** 2 + 2 * (b[i].conj() * live).real
    assert np.max(abs(abs(a) ** 2 + clicked - 1)) < 2e-12 and min(clicked) >= 0
    return clicked


def response(w, n, window, strength):
    result = []
    for linear in (False, True):
        r, f = timing(n, *window, linear)
        if strength:
            rate = contact(w, r, f, GAPS, strength)
        else:
            y = f[:, None] * np.exp(1j * r[:, None] * GAPS[None, :])
            rate = (y.conj() * matmul_toeplitz(w[:n], y)).real.sum(axis=0)
        assert rate[321] > rate[10]
        result.append(rate / (rate[321] - rate[10]))
    return np.array(result)


def measure(curves, limit=24):
    k = 10 * limit + 1
    x = GAPS[:k]
    u, v = curves[:, :k]
    width = 4 * simpson(v, x=x)
    zeroth = simpson(u - v, x=x)
    total = simpson((x * x - width) * (u - v), x=x)
    return dict(
        width=float(width),
        zeroth=float(zeroth),
        total=float(total),
        ratio=float(total / zeroth**2),
    )


def balance(w):
    n = 768
    r, f = timing(n, *WINDOWS["main"], False)
    freq = np.array([1.0, 2.0, 3.0, 5.0, 8.0])
    up, down = np.split(contact(w, r, f, np.r_[freq, -freq], 0.02), 2)
    # Retune the cost per write so two writes advance the supplied modular phase.
    scale = np.r_[np.diff(r), r[-1] - r[-2]] / 2
    live = 1.0 + 0j
    b = np.zeros(n, complex)
    clicks = []
    for i in range(n):
        q = -1j * np.sin(0.02 * f[i]) * np.exp(1j * r[i])
        c = np.cos(0.02 * f[i])
        mark = b[:i] @ w[i:0:-1] if i else 0j
        b[i] = q * live + (c - 1) * mark
        live = c * live - q.conjugate() * mark
        clicks.append(1 - abs(live) ** 2)
    assert abs(clicks[-1] - up[0]) < 2e-12
    work = float(np.diff(scale) @ clicks[:-1])
    impulse = float(scale @ np.diff(np.r_[0, clicks]))
    return dict(
        gaps=freq.tolist(),
        up=up.tolist(),
        down=down.tolist(),
        slopes=(np.log(down / up) / freq).tolist(),
        excited=(up / (up + down)).tolist(),
        unit_gap=dict(end=float(scale[-1] * up[0]), retuning=work, contact=impulse),
    )


def collect():
    e, d = wien.signs()
    base = e * d
    both = delayed(e) * delayed(d)
    rows = {}
    for name, window in WINDOWS.items():
        signal = response(both, 768, window, 0.0005)
        rows[name] = dict(
            finite={j: measure(signal, j) for j in [16, 20, 24, 28, 32]},
            weak={
                n: measure(response(both, n, window, 0)) for n in [96, 192, 384, 768]
            },
            controls={
                label: measure(response(w, 768, window, 0))
                for label, w in [
                    ("original", base),
                    ("combined", delayed(base)),
                    ("first", delayed(e) * d[:-1]),
                    ("second", e[:-1] * delayed(d)),
                ]
            },
            stronger=measure(response(both, 768, window, 0.0025)),
        )
    return dict(
        manifest=wien.digest(wien.MAN),
        source=wien.digest(wien.SOURCE),
        original_taps=[1542, 1543, 1544, 1545],
        paired_taps=list(range(1541, 1547)),
        local_writes_per_sweep=2,
        windows=WINDOWS,
        contact=0.0005,
        comparison=rows,
        original_meter=balance(base),
    )


if __name__ == "__main__":
    (wien.HERE / "guide_meter.json").write_text(
        json.dumps(collect(), indent=2, allow_nan=False) + "\n"
    )
