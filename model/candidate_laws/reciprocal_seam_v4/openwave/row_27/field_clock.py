"""An electric field comparison on two balanced r3000 launches."""

from fractions import Fraction as F
import json
from math import hypot, sin
from pathlib import Path

from ..row_26 import balanced_signal as bs

OUT = Path(__file__).with_suffix(".json")


def solve(links, curls, retention=F(1)):
    """Use only E0..E2 and the first two pairs of signed electric curls."""
    e, f, h = links
    (x, y), (u, v) = curls
    det = u * y - x * v
    if not det:
        raise ValueError("dependent face readings")
    d = f - e
    k = h - f - retention * d
    return (v * d - y * k) / det, (u * d - x * k) / det


def last(links, curls, retention=F(1)):
    a, b = solve(links, curls[:2], retention)
    x, y = curls[2]
    return retention * (links[2] - links[1]) - a * x + b * y


def readings(t, u):
    p, labels, e, pairs, bk = bs.prepare(t, u)
    labels[bk[0]] = 2
    g = p.chart
    indices = [g.index[d] for d in (bk, bk[::-1])]
    b = [F()] * len(g.area)
    costs, jumps = bs.launch(p, labels, e, b, pairs)  # b and z both vanish here
    assert costs == ["0"] * 3
    links = [e[bk]]
    curls = []
    magnetic = []
    for _ in range(3):
        curls.append(tuple(sum(e[d] for d in g.boundary[i]) for i in indices))
        e, b = bs.pw.iw.wave.advance(g, e, b)
        links.append(e[bk])
        magnetic.append(tuple(b[i] for i in indices))
    z = [f / (3 * area) for f, area in zip(b, g.area, strict=True)]
    costs, back = bs.launch(p, labels, e, z, pairs)
    assert costs == ["0"] * 3 and all(back[d] == -j for d, j in jumps.items())
    assert e[bk] == links[3]
    return links, curls, magnetic[0][0], bs.pw.iw.meter(p, bk, labels, e)[1]


def trial(t):
    links, curls, left, observed = readings(t, 0)
    start = links[:3]
    a, r = solve(start, curls[:2])
    delta = last(start, curls)
    # d3 is affine in retention after re-solving the first two equations.
    slope = delta - last(start, curls, F())
    assert slope
    rho = 1 + (links[3] - links[2] - delta) / slope
    (x, y), (u, v) = curls[:2]
    det = u * y - x * v
    h = -left / x
    predicted = links[2] + delta
    angle, chi = bs.calibration()
    d = chi * float(F(1, 2) - predicted)
    w = hypot(angle, d)
    odd = 0.5 - d * angle * (sin(w) / w) ** 2
    return dict(
        t=t,
        E=list(map(str, links)),
        curls=[list(map(str, row)) for row in curls],
        coefficients=[str(a), str(r)],
        delta3=str(delta),
        held_E3=str(predicted),
        determinant=str(det * slope),
        retention=str(rho),
        delta3_at_95_percent=str(last(start, curls, F(19, 20))),
        left_b1=str(left),
        field_step=str(h),
        odd_prediction=odd,
        odd_read=observed,
    )


def transfer(u, calibrated):
    """Do not fit this preparation. Predict the last change, including its sign."""
    a, b = map(F, calibrated)
    links, curls, _, odd = readings(0, u)
    delta = sum(-a * x + b * y for x, y in curls)
    return dict(
        t=0,
        u=u,
        curls=[list(map(str, row)) for row in curls],
        delta3=str(delta),
        read=str(links[3] - links[2]),
        E3=str(links[3]),
        odd_read=odd,
    )


def report():
    p, _, _, _, bk = bs.prepare(0, 0)
    g = p.chart
    rows = [trial(t) for t in (0, 2)]
    return dict(
        manifest=p.faces["runs"]["level202-r3000"],
        BK=bk,
        boundaries=[g.boundary[g.index[d]] for d in (bk, bk[::-1])],
        trials=rows,
        step_ratio=str(F(rows[0]["field_step"]) / F(rows[1]["field_step"])),
        transferred=[transfer(u, rows[0]["coefficients"]) for u in (-2, 2)],
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
