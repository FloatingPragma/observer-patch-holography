"""Necessary inertial chart bounds for a reference clock and one reported path."""

import json
import numpy as np

from . import order, sky


def slack(a, b, r, s, chord):
    # Each p and f time is allowed error h in the favourable direction.
    def room(h):
        return (a + 2 * h) * (b + 2 * h) - max(0, r - h) * max(0, s - h) * chord**2

    if room(0) >= 0:
        return 0.0
    lo, hi = 0.0, float(min(r, s))
    for _ in range(48):
        m = (lo + hi) / 2
        if room(m) < 0:
            lo = m
        else:
            hi = m
    return lo


def score(dates, sites, ref, dirs, stop, home):
    bounded = (ref[:, 0] >= 0) & (ref[:, 1] <= stop)
    dates = dates[bounded]
    sites = sites[bounded]
    ref = ref[bounded]
    p, f = ref.T
    if (
        len(p) < 2
        or np.any(p > dates)
        or np.any(dates > f)
        or np.any(np.diff(ref, axis=0) < 0)
    ):
        raise ValueError("unusable clock pairs")
    same = sites == home
    if np.any((p == dates) != same) or np.any((f == dates) != same):
        raise ValueError("local coincidence")
    radius = np.maximum(0, (f - p) / 2 - 1)
    n = dirs[sites]
    best = np.inf
    limit = np.inf
    total = deficit = impossible = 0
    for i in range(len(p) - 1):
        j = slice(i + 1, None)
        product = (1.0 + p[j] - p[i]) * (1.0 + f[j] - f[i])
        step = (dates[j] - dates[i]).astype(float)
        rate2 = product / step**2
        k = rate2.argmin()
        if rate2[k] < best:
            best = float(rate2[k])
            speed = i, i + 1 + int(k)
        chord2 = np.sum((n[j] - n[i]) ** 2, axis=1)
        available = product - radius[j] * radius[i] * chord2
        k = available.argmin()
        if available[k] < limit:
            limit = float(available[k])
            which = i, i + 1 + int(k)
        deficit += int(np.sum(product < step**2))
        impossible += int(np.sum(available < -1e-10))
        total += len(step)
    i, j = which
    x, y = float(1 + p[j] - p[i]), float(1 + f[j] - f[i])
    r, s = map(float, radius[[i, j]])
    chord = float(np.linalg.norm(n[i] - n[j]))
    rows = np.column_stack([dates, sites, p, f])
    # An explicit placement for the one-way implications between closes.
    placed = n / 4
    placed[same] = 0
    elapsed = np.diff(dates).astype(float)
    rate = np.sqrt(1 - np.sum(np.diff(placed, axis=0) ** 2, axis=1) / elapsed**2)
    return dict(
        home=home,
        bounded=len(p),
        first=int(dates[0]),
        last=int(dates[-1]),
        pairs=total,
        unit_deficits=deficit,
        upper_rate=float(np.sqrt(best)),
        rate_pair=rows[list(speed)].tolist(),
        impossible=impossible,
        minimum_square=limit,
        pair=rows[[i, j]].tolist(),
        radius_min=[r, s],
        product=x * y,
        chord=chord,
        necessary_shift=slack(x, y, r, s, chord),
        necessary_direction_error=float(max(0, chord - np.sqrt(x * y / (r * s))) / 2)
        if r * s > 0
        else 0.0,
        forward_min_rate=float(min(rate)),
    )


def report(panel):
    info, dates, sites, data = order.read(panel)
    dirs = sky.directions(info)[:, :3]
    return dict(
        source=sky.run.booking.digest(sky.HERE / "observed" / (panel + "_order.json")),
        origins=[
            score(dates, sites, data[:, k], dirs, info["passes"], who)
            for k, who in enumerate(order.HOMES)
        ],
    )


if __name__ == "__main__":
    print(json.dumps({key: report(key) for key in sky.KEYS}, indent=1, allow_nan=False))
