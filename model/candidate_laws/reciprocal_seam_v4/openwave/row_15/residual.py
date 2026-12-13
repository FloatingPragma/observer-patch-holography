"""Stationary duration information beyond the mean of the six neutral swaps."""

import numpy as np

from . import companion_shift as c

e = c.e
G = np.pi / 4
KS = (0, 1 / 3, 1)


def price(k):
    return 52 / 27 + G * (34 / 3 - k)


def neutral():
    swaps = []
    for j in range(3):
        perm = list(range(4))
        perm[j], perm[j + 1] = j + 1, j
        order = [
            c.NEUTRAL.index(tuple(sorted(perm[i] for i in pair))) for pair in c.NEUTRAL
        ]
        swaps.append(np.eye(6)[order])
    one = np.ones((6, 6)) / 6
    third = (np.eye(6) - np.eye(6)[::-1]) / 2
    return swaps, (np.eye(6) - third - one, third, one)


def layouts(mounted=False):
    chart = e.m.route(12, mounted)
    data = e.m.sector(12)[0]
    rows = c.sectors(data)[:, 0]
    q = np.asarray(e.m.Q)[data[0][rows]]
    assert q.shape == (13860, 12)
    cut = data[3][rows, :11]
    delta = (cut + np.diff(q, axis=1)) ** 2 - cut**2
    return chart, q, (cut**2).sum(1), delta


def keep_order(mask, swaps, order, d):
    # Full local rotation for equal-charge seats. Second component is i d/dd.
    n = len(swaps[0])
    a = np.tile(np.eye(n, dtype=complex), (len(mask), 1, 1))
    b = np.zeros_like(a)
    ranks = mask.cumsum(1) - 1
    phase = np.exp(-2j * G * d)
    for j in order:
        for r, s in enumerate(swaps):
            take = np.flatnonzero(mask[:, j] & mask[:, j + 1] & (ranks[:, j] == r))
            if len(take):
                odd = np.eye(n) - s
                move = np.eye(n) + (phase - 1) * odd / 2
                b[take] = move @ b[take] + G * phase * odd @ a[take]
                a[take] = move @ a[take]
    return a, b


def calculate(chart, q, power, delta, d):
    order = sum(chart["layers"], [])
    assert sorted(order) == list(range(11)) and len(chart["layers"]) == 4
    # A return to the same electric layout has zero transfer on every cut.
    h = power / 27
    x = np.exp(-1j * d * h)
    y = h * x
    for j in order:
        take = np.flatnonzero(q[:, j] != q[:, j + 1])
        t = delta[take, j] / 216
        w = np.hypot(G, t)
        a = np.exp(-1j * d * (G + t))
        b = a * (np.cos(d * w) + 1j * t * np.sin(d * w) / w)
        db = (G + t) * b - a * (1j * w * np.sin(d * w) + t * np.cos(d * w))
        y[take] = b * y[take] + db * x[take]
        x[take] *= b
    col, dcol = keep_order(q == 1, e.m.colour(), order, d)
    col, dcol = [np.trace(z, axis1=1, axis2=2) / 5 for z in (col, dcol)]
    x, y = x * col, y * col + x * dcol
    swaps, projectors = neutral()
    a, b = keep_order(q == 0, swaps, order, d)
    for k, p in zip(KS, projectors, strict=True):
        t, dt = [np.einsum("ijk,kj->i", z, p) / np.trace(p) for z in (a, b)]
        yield k, round(np.trace(p)), (x * t, y * t + x * dt, price(k) * x * t)


def trace_blocks(mounted=False, d=1.0, k=None):
    """Per charge normalized (tr U, i tr U', tr D0 U). Cyclicity is global."""
    values = list(calculate(*layouts(mounted), d))
    if k is not None:
        return values[KS.index(k)][2]
    return tuple(sum(r * t[i] for _, r, t in values) / 6 for i in range(3))


def moments(t):
    u, du, base = np.mean(t, axis=1)
    z = du - base
    return dict(
        normalized_u_re=float(u.real),
        normalized_u_im=float(u.imag),
        normalized_du_re=float(du.real),
        normalized_du_im=float(du.imag),
        normalized_re=float(z.real),
        normalized_im=float(z.imag),
    )


def read(mounted=False):
    inputs = layouts(mounted)
    values = list(calculate(*inputs, 1.0))
    total = moments(sum(r * np.asarray(t) for _, r, t in values) / 6)
    return dict(
        release="20261203-electric-seams-v1",
        manifest_sha256=e.m.source(mounted)[0]["manifest_sha256"],
        **inputs[0],
        dimension=415800,
        **total,
        sectors=[
            dict(k=k, dimension=r * 5 * 13860, **moments(t)) for k, r, t in values
        ],
    )


if __name__ == "__main__":
    e.cli(read, __file__)
