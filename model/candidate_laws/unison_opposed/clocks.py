"""Spectral clock, using the echo ruler and local phase readings only."""

import numpy as np
from .law import ETA
from ..unison_tally.meters import require

Z = 0.5001e-6 * np.sqrt(2.0)


def split(f, dist, init, theta):
    # For every observed sector fit cos(omega) from the triplet averages
    # alone. Keep also the separately accumulated left power.
    m = dist.shape[0]
    adj = (dist == 1).astype(float) / 3.0
    u, B = np.linalg.eigh(adj)
    require(np.max(abs(adj @ B - B * u)) < 1e-10, "spectrum")
    panels = np.split(np.arange(m), np.flatnonzero(np.diff(u) > 1.0e-9) + 1)
    # samples x (right,left) x setting x mode
    y = f.mean(axis=-1).transpose(0, 2, 3, 1) @ B
    lum = init @ B
    y = y.transpose(0, 3, 1, 2)
    a = y[1:-1]
    d = (y[:-2] + y[2:]) / 2
    er = Z * np.sqrt(m) + 1e-9
    n, b = np.cos(theta), np.sin(theta)
    ca, sa = np.cos(ETA), np.sin(ETA)
    expected = np.column_stack(
        [
            n * u,
            n * ca * u - b * sa,
            n * ca * u + b * sa,
            np.cos(theta + ETA) * u,
            np.cos(theta - ETA) * u,
        ]
    )
    require(np.max(abs(d - a * expected[None, :, None, :])) <= 2 * er, "frequency")
    prev, cur = y[:2]
    worst = 0.0
    for j in range(2, len(y)):
        prev, cur = cur, 2 * expected[:, None, :] * cur - prev
        worst = max(worst, float(np.max(abs(cur - y[j])) / (2 * j * er)))
    require(worst <= 1, "held predictions")
    out = dict(
        groups=len(panels),
        resolved_clock=0,
        changed_rate=0,
        wrong_units=0,
        chirality=0,
        worst=worst,
        samples=int((len(y) - 2) * y[0].size),
        rest=None,
    )
    for g in panels:
        # A basis change within a repeated eigenvalue must leave even
        # the decision about detector resolution unchanged.
        length = np.linalg.norm(a[:, g], axis=1)
        dot = (d[:, g] * a[:, g].conj()).real.sum(axis=1)
        fit = np.divide(dot, length**2, out=np.zeros_like(length), where=length > er)
        err = np.divide(2 * er, length, out=np.full_like(length, 2), where=length > er)
        lo = np.maximum(-1, (fit - err).max(axis=(0, 1)))
        hi = np.minimum(1, (fit + err).min(axis=(0, 1)))
        require(np.all(lo <= hi), "interval")
        r = float(np.mean(u[g]))
        if abs(r - 1) < 1e-8 and lo[0] > -1:
            out["rest"] = np.arccos([hi[0], lo[0]]).tolist()
        s = np.sqrt(max(0, 1 - (n * r) ** 2))
        slo = np.sqrt(max(0, 1 - max(abs(lo[0]), abs(hi[0])) ** 2))
        shi = np.sqrt(max(0, 1 - max(0, lo[0], -hi[0]) ** 2))
        if slo < 0.01 or s < 0.01:
            continue

        def divide(j):
            v = np.array([lo[j + 1] - hi[j], hi[j + 1] - lo[j]]) / (2 * sa)
            x = np.outer(v, [1 / slo, 1 / shi])
            return float(x.min()), float(x.max())

        x1, x2 = divide(1)
        h1, h2 = divide(3)
        v2 = n * n * (1 - r * r) / s**2
        require(
            x1 - 1.0e-8 <= b / s <= x2 + 1.0e-8
            and h1 - 1.0e-8 <= r * b / s <= h2 + 1.0e-8,
            "response",
        )
        require(abs((b / s) ** 2 + v2 - 1) < 1.0e-9, "rate")
        if x2 - x1 < 0.05:
            out["resolved_clock"] += 1
            if h2 < x1 or x2 < h1:
                out["changed_rate"] += 1
            if x1 > b / np.arccos(n * r) or x2 < b / np.arccos(n * r):
                out["wrong_units"] += 1
        # A separate readout without clock spectators. An L-only triplet
        # average prepared from a common R has amplitude proportional to
        # sin(t omega). Eliminate the unknown time origin with two frames.
        w = np.linalg.norm(lum[g])
        if w < 1.0e-5:
            continue
        signals = y[:, g, 1, 0]
        power = np.linalg.norm(signals, axis=1)
        target = w * w * (1 - v2)
        left = signals[:-1]
        right = signals[1:]
        joint = (
            power[:-1] ** 2
            + power[1:] ** 2
            - 2 * n * r * (left.conj() * right).sum(axis=1).real
        )
        de = 4 * er * (power[:-1] + power[1:] + er) + 1e-9
        require(np.all(abs(joint - s * s * target) <= de), "unprobed transfer")
        out["chirality"] += 1
    return out


E = 0.5001e-6


def front(q, dist, u, near):
    d = dist[0]
    # The opening at home 0 precedes the first of the two transmissions
    # ending with the adjacent return. T=2 is obtained from the echo itself.
    tick = 2 + np.arange(len(q))
    require((q[d[None, :] > tick[:, None]] <= E).all(), "outside")
    count = np.zeros(len(d), int)
    count[0] = 1
    for r in range(1, int(d.max()) + 1):
        ids = np.where(d == r)[0]
        pre = near[ids]
        count[ids] = np.minimum(2, (count[pre] * (d[pre] == r - 1)).sum(1))
    pick = (count == 1) & (d >= 2) & (d <= tick[-1])
    rad = d[pick]
    y = q[rad - 2, np.where(pick)[0]]
    ref = u ** (2 * rad) * (4.0 / 9) ** (rad - 1) / 3
    require(np.max(abs(ref - y), initial=0.0) <= E + 1e-11, "leading response")
    bit = y > E
    spread = (q > E).sum(1)
    require(abs(q.sum(1) - 1).max() <= len(d) * E, "sum")
    return dict(
        front=int(len(y)),
        seen=int(bit.sum()),
        limit=int(rad[bit].max(initial=0)),
        unit_rejected=int((abs(y - (4.0 / 9) ** (rad - 1) / 3) > E).sum()),
        spread=int(spread.max()),
        peak=float(q.max()),
        later_returns=int((q[tick > 2, 0] > E).sum()),
    )
