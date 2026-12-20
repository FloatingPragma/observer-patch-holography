"""Weigh the cut from its reported meters. Only the validation uses transfers."""

from math import sqrt

import numpy as np
from scipy.stats import norm

from .. import front
from . import run


def cut(mesh):
    inside = np.isin(mesh.pair, run.INSIDE).astype(int)
    g = inside[:, 0] - inside[:, 1]
    if {tuple(sorted(x)) for x in run.CUT} != set(map(tuple, mesh.pair[g != 0])):
        raise ValueError("not the boundary")
    for corners, ids, backwards in mesh.rings:
        if np.any(((1 - 2 * backwards) * g[ids]).sum(axis=1)):
            raise ValueError("nonzero circulation")
    return g


def certify(arm, setting):
    """Validate actual routes before attributing a sign to a transported hand."""
    i, t, h = arm
    panel, k, s, b, j = setting
    if (
        not run.eligible(setting, h)
        or i["initial_loads"] != run.start_load(s).tolist()
        or list(np.argsort(i["ballots"])[::-1]) != run.RANK
        or i["strict_repairs"] != 1 + 6 * abs(s)
    ):
        raise ValueError("opening or terminal")
    mesh = front.field.layout(i)
    g = cut(mesh)
    for x, y in run.CUT:
        if (t["lab"][0, x, 0], t["lab"][0, y, 0]) != (y, x):
            raise ValueError("cut not first")
    w = front._words(i)
    gains = front._gains(mesh, w, t["lab"])
    expected = np.zeros_like(gains)
    expected[0] = s * g
    if mesh.pair[[0, 6, 26]].tolist() != [[1, 2], [2, 9], [9, 18]]:
        raise ValueError("wrong path")
    expected[-1, [0, 6, 26]] = 1
    np.testing.assert_array_equal(expected, gains)
    # The only odd loads that move on release carry the vacancy first to 2 then 9.
    # There is no other change at these stations before the even meeting.
    for site, contacts in [
        (1, [(2, 12)]),
        (2, [(1, 28), (9, 12)]),
        (9, [(2, 28), (18, 22)]),
        (18, [(9, 58)]),
    ]:
        actual = [
            (int(v), int(c))
            for v, c in zip(t["lab"][-1, site], w[-1, site])
            if c // 27 != c // 3 % 3
        ]
        if actual != contacts:
            raise ValueError("lost trace")
    z = abs(t["lo"] - t["hi"]) / np.sqrt(12)
    expected = np.full_like(z, 2 * np.pi)
    expected[-1, 26] = (2 - b) * np.pi
    start = 0 if panel == "quiet" else -1
    np.testing.assert_allclose(z[start:], expected[start:], atol=1e-11, rtol=0)
    if np.count_nonzero(h[:k]) != 12 * abs(s):
        raise ValueError("unexpected read")
    return g


def observations(chart, lo, hi, close):
    """Reader for step k+1. Use no closing measurement at release or experimental label."""
    mesh = front.field.layout(chart)
    g = cut(mesh)
    edges = np.flatnonzero(g)
    x = close[:-1, edges] * g[edges]
    y = (lo[1:, edges] + hi[1:, edges]) * g[edges] / 2
    if not np.array_equal(mesh.pair[edges[0]], [2, 9]):
        raise ValueError("wrong withheld edge")
    return x, y


def sample(arm):
    i, t, _ = arm
    chart = {k: i[k] for k in ("faces", "partners", "level")}
    return observations(chart, t["lo"], t["hi"], t["close"])


def estimate(m, variance):
    sd = sqrt(variance)
    h = norm.ppf(0.975) * sd
    return dict(
        mean=float(m),
        se=sd,
        work=float(m * m - variance) / 2,
        interval=[
            max(0.0, abs(float(m)) - float(h)) ** 2 / 2,
            (abs(float(m)) + float(h)) ** 2 / 2,
        ],
    )


def weigh(x, y):
    k = len(x)
    if x.shape != y.shape or x.shape != (k, 6):
        raise ValueError("missing data")
    means = (x + y).mean(axis=0) / 2

    def choose(m):
        return int(np.clip(np.rint(m), -1, 1))

    other = float(means[1:].mean())
    return dict(
        close=estimate(x.mean(), 1 / (2 * k)),
        opening=estimate(y.mean(), 1 / (2 * k)),
        both=estimate(means.mean(), 1 / (4 * k)),
        five=other,
        local=float(means[0]),
        edge_square=float((means[0] - other) ** 2 / (1.8 / k)),
        five_sign=choose(other),
        local_sign=choose(means[0]),
        active=bool(abs(means.mean()) > 0.5),
    )


def compare(arms):
    """Contrasts between executions at fixed k and setting. Common errors cancel."""
    baseline = arms[0]
    i, t, h = baseline
    g = cut(front.field.layout(i))
    results = {}
    for sign in (-1, 1):
        q, r, j = arms[sign]
        errors = {}
        for key in ("rate", "lo", "hi", "close"):
            delta = r[key] - t[key]
            if key in ("lo", "hi"):
                delta = delta[1:]
            target = 0 if key == "rate" else sign * g
            errors[key] = float(np.max(np.abs(delta - target)))
        close, opening = sample(arms[sign])
        x, y = sample(baseline)
        # W from the signed first impulse, or from the independently noisy opening.
        results[str(sign)] = dict(
            max_error=errors,
            work_close=float(sign * (close[0] - x[0]).sum() / 12),
            work_opening=float(sign * (opening[0] - y[0]).sum() / 12),
            held_out_error=float(
                np.max(abs((close - x)[:, 0] - (close - x)[:, 1:].mean(axis=1)))
            ),
        )
    return results
