"""Local electric test of a time-dependent scalar surface action."""

import itertools
import json
from fractions import Fraction as F
from pathlib import Path

from ..row_26 import balanced_signal as bs

OUT = Path(__file__).with_suffix(".json")
SITES = (7764, 7767, 7765, 7786, 7787, 7784)
RIM = tuple(
    bs.pw.iw.wave.link(a, b) for a, b in zip(SITES, SITES[1:] + SITES[:1], strict=True)
)
TRAIN = (2, 5, 3)  # X to Y, B to A, Y to K


def observe(t, u):
    p, labels, e, pairs, bk = bs.prepare(t, u)
    labels[bk[0]] = 2
    g = p.chart
    f = g.index[bk[::-1]]
    assert sorted(RIM) == g.boundary[f]
    neighbours = [g.index[d[::-1]] for d in RIM]
    # E at 3 needs the third ring about f. Every face needed is enrolled.
    seen = {f}
    for _ in range(3):
        seen.update({g.index[b, a] for i in seen for a, b in g.boundary[i]})
    b = [F()] * len(g.area)
    start = labels.copy()
    cost, _ = bs.launch(p, labels, e, b, pairs)
    links, curls = [], []
    for _ in range(3):
        links.append([e[d] for d in RIM])
        curls.append([sum(e[d] for d in g.boundary[i]) for i in neighbours + [f]])
        e, b = bs.pw.iw.wave.advance(g, e, b)
    links.append([e[d] for d in RIM])
    z = [x / (3 * size) for x, size in zip(b, g.area, strict=True)]
    back, _ = bs.launch(p, labels, e, z, pairs)
    assert start == labels and cost + back == ["0"] * 6
    return links, curls


def det(rows):
    (a, b, c), (d, e, f), (g, h, i) = rows
    return a * (e * i - f * h) + b * (f * g - d * i) + c * (d * h - e * g)


def first(links, curls):
    """Two updates, three rim links and four face curls. No measured areas."""
    a, b, c = links
    x, y = curls
    rows = []
    for j in TRAIN:
        d = b[j] - a[j]
        rows.append(
            [d * x[j], d * y[j], x[-1] * y[j] - y[-1] * x[j], (c[j] - b[j]) * x[j]]
        )
    matrix = [r[:3] for r in rows]
    den = det(matrix)
    return [det([r[:j] + [r[3]] + r[j + 1 : 3] for r in rows]) / den for j in range(3)]


def differences(links):
    return [
        [y - x for x, y in zip(a, b, strict=True)] for a, b in itertools.pairwise(links)
    ]


def trial(t, u):
    e, x = observe(t, u)
    d = differences(e)
    rho, ratio, gamma = first(e[:3], x[:2])
    weights = [(v * ratio / gamma + x[0][-1]) / x[0][j] for j, v in enumerate(d[0])]

    def driver(k):
        return [w * x[k][j] - x[k][-1] for j, w in enumerate(weights)]

    held = [rho * v + gamma * y for v, y in zip(d[0], driver(1), strict=True)]
    assert held == d[1]
    # Fit the last update separately, now with the weights calibrated.
    a, b = TRAIN[:2]
    y = driver(2)
    den = d[1][a] * y[b] - d[1][b] * y[a]
    r2 = (d[2][a] * y[b] - d[2][b] * y[a]) / den
    g2 = (d[1][a] * d[2][b] - d[1][b] * d[2][a]) / den
    held3 = [r2 * v + g2 * w for v, w in zip(d[1], y, strict=True)]
    assert held3 == d[2]
    return {
        "launch": [t, u],
        "electric": e,
        "curls": x,
        "relative_inverse_areas": weights,
        "optical": [gamma / ratio, gamma, g2],
        "kinetic_ratios": [rho, r2],
        "duration_ratios": [ratio / rho, g2 / (gamma * r2)],
        "scale_squared_ratios": [ratio / rho**2, g2 / (gamma * r2**2)],
        "predicted_second": held,
        "predicted_third": held3,
    }


def report():
    p = bs.prepare(0)[0]
    return {
        "manifest": p.faces["runs"]["level202-r3000"],
        "rim": RIM,
        "fit": TRAIN,
        "launches": [trial(0, 0), trial(2, 0), trial(0, -2)],
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, default=str))
