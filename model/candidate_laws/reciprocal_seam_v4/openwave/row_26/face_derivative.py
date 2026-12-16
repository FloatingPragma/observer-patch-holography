"""Recover a logarithmic field-action derivative from electric records before closure."""

from fractions import Fraction as F
from itertools import accumulate
import json
from pathlib import Path

from ..row_27 import field_clock
from . import balanced_signal as bs

OUT = Path(__file__).with_suffix(".json")
# Integer initial circulations. No changed field update or extra charge.
LOOPS = [
    [4080, 4083, 2],
    [4080, 4592, 2],
    [4404, 7416, -2],
    [6969, 6971, -1],
    [7001, 7003, 1],
    [7017, 7019, 3],
    [7424, 7427, -1],
    [7424, 7760, 1],
    [7425, 7436, -1],
    [7448, 7460, 3],
    [7553, 7555, -1],
    [7557, 7559, -1],
    [7560, 7584, 1],
    [7817, 7819, -1],
]


def setup(level):
    p, labels, e, pairs, bk = bs.prepare(0, 0)
    g = p.chart
    h = p.faces["homes"]
    labels[h["B"]] = 2
    x, _ = bs.pw.iw.wave.link(7765, 7786)
    gx = h["G"], x
    holders = {h[k] for k in "ABK"}
    edges = set(pairs + [tuple(p.reg["panels"][k]["tap"]) for k in "PQ"])
    edges.update((a, b) for a in holders for b in g.rows[a] if b > 0)
    taps = sorted({tuple(sorted(d)) for d in edges})
    cells = {g.face(*d) for pair in taps + [gx] for d in (pair, pair[::-1])}
    for _ in range(2):
        cells |= {g.face(b, a) for i in cells for a, b in g.boundary[i]}
    for i, j, n in LOOPS:
        f = g.face(*bs.pw.iw.wave.link(i, j))
        for d in g.boundary[f]:
            bs.fr.outside.add(e, d, level * n)
    bs.fr.check_charges(e, labels)
    return p, labels, e, pairs, bk, taps, gx


def inference(links, curls):
    """The last field record and the magnetic calibration are withheld."""
    a = field_clock.solve(links[:3], curls[:2])
    accumulated = [list(accumulate(column)) for column in zip(*curls, strict=True)]
    return [c * sum(r * r for r in col) for c, col in zip(a, accumulated, strict=True)]


def trial(level):
    p, labels, e, pairs, bk, taps, gx = setup(level)
    g = p.chart
    h = p.faces["homes"]
    pilot = bs.pw.iw.wave.link(7772, 7775)
    for d in (pilot, pilot[::-1]):
        g.face(*d)
    start = labels.copy()
    z = [F()] * len(g.area)
    faces = [g.index[d] for d in (bk, bk[::-1])]
    cost, _ = bs.launch(p, labels, e, z, pairs)
    links, readings, mag, curls, extra = [], [], [], [], []
    early = []
    for k in range(4):
        if k < 2:
            early.append(str(e[pilot]))
        links.append(e[bk])
        readings.append([str(e[d]) for d in taps])
        mag.append([3 * g.area[i] * z[i] for i in faces])
        if k < 3:
            curls.append([sum(e[d] for d in g.boundary[i]) for i in faces])
            extra.append(e[gx])
            e, z = bs.fr.balance.step(g, (e, z))
    back, _ = bs.launch(p, labels, e, z, pairs)
    assert cost + back == ["0"] * 6 and labels == start
    estimate = inference(links[:3], curls)
    held = [
        sum(s * s for s in column) / g.area[i]
        for i, column in zip(faces, zip(*mag, strict=True), strict=True)
    ]
    assert estimate == held
    ab = h["A"], h["B"]
    return dict(
        level=level,
        electric=readings,
        GX=list(map(str, extra)),
        first_link=early,
        curls=[list(map(str, r)) for r in curls],
        inferred=list(map(str, estimate)),
        held_b=[list(map(str, r)) for r in mag],
        BK=bs.pw.iw.meter(p, bk, labels, e),
        AB=bs.pw.iw.meter(p, ab, labels, e),
    )


def report():
    p, _, _, _, _, taps, gx = setup(0)
    short = [trial(k) for k in (0, 1, -1)]
    origin = short[0]
    for r in short:
        assert r["electric"] == origin["electric"]
        assert r["held_b"][:3] == origin["held_b"][:3]
        assert r["BK"] == origin["BK"] and r["AB"] == origin["AB"]
        assert F(r["GX"][-1]) - F(origin["GX"][-1]) == F(-r["level"], 81)
    return dict(
        manifest=p.faces["runs"]["level202-r3000"], taps=taps, GX=gx, trials=short
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
