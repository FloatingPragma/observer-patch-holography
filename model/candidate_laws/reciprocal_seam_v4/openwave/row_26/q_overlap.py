"""Two further receivers on the same sharp terminal words as Q."""

import json
from collections import defaultdict
from fractions import Fraction as F
from pathlib import Path

from ...dynamics import Sector
from . import balanced_signal as bs

OUT = Path(__file__).with_suffix(".json")
WORDS = ("AD", "AC", "BD", "BC")
LINK = bs.pw.iw.wave.link


def setup():
    p = bs.prepare(0)[0]
    h = {**p.faces["homes"], "Y": LINK(7786, 7787)[0]}
    tickets = {
        bs.fr.pw.ORDER[i] + bs.fr.pw.ORDER[j]: a[-1] for i, j, *a in p.reg["edges"]
    }
    names = sorted(("AB", "BC", "CD"), key=tickets.get)
    assert names == ["BC", "AB", "CD"]
    s = Sector(
        [(h[i], h[j]) for i, j in names],
        {h[a]: 5 if a in "AD" else 1 for a in "ABCD"},
        [1, -2, 2],
    )
    assert s.layers == ((0,), (1, 2))
    order = [
        "".join(a for a in "ABCD" if w[s.owners.index(h[a])] == 5) for w in s.words
    ]
    return p, h, s, [order.index(w) for w in WORDS]


def launch(h, s, j):
    e = defaultdict(F)
    labels = dict(zip(s.owners, s.words[j], strict=True))
    for edge, x in zip(s.edges, s.fluxes[j], strict=True):
        bs.fr.outside.add(e, edge, F(x))
    for (a, b), x in zip(("AG", "BK", "KY", "DE"), (-1, -2, -1, -1), strict=True):
        bs.fr.outside.add(e, (h[a], h[b]), F(x))
        labels[h[b]] = 1
    left, right = LINK(7413, 7458)
    labels[left] = 4
    labels[right] = 0
    bs.fr.check_charges(e, labels)
    return e


def slope(row):
    return (row[1] + row[2] - row[0] - row[3]) / 2


def receiver(g, traces, link, stop):
    sides = [g.index[d] for d in (link, link[::-1])]
    # A link at write 3 requires two extra rings of incident faces.
    seen = set(sides)
    for _ in range(2):
        seen.update({g.index[b, a] for j in seen for a, b in g.boundary[j]})
    raw = [[e[link] for e, b in t] for t in traces]
    left, right = [[tuple(b[f] for e, b in t) for t in traces[1:]] for f in sides]

    def powers(seq, i):
        def derivative(limit):
            return sum(slope([v * v / g.area[i] for v in row]) for row in seq[:limit])

        return [derivative(n) for n in (1, 2, 3)]

    mid = raw[stop]
    centre = sum(mid) / 4
    step = max(mid) - centre
    trit = [(v - centre) / step for v in mid]
    assert set(trit) == {-1, 0, 1}
    assert len(set(raw[stop + 1])) == 4
    return {
        "link": link,
        "stop": stop,
        "electric": raw,
        "weights": [g.area[i] for i in sides],
        "b_left": left,
        "b_right": right,
        "area_slopes": [powers(left, sides[0]), powers(right, sides[1])],
        "centre": centre,
        "step": step,
        "trit": list(map(int, trit)),
        "variance_slope": slope([(v - centre) ** 2 for v in mid]),
        "conditional_slope_bits": slope([F(x == 0) for x in trit]),
    }


def report():
    p, h, s, order = setup()
    g = p.chart
    # Enroll Q's two additional face rings from the same signed adjacency.
    a, b = p.reg["panels"]["Q"]["tap"]
    seen = {g.face(a, b), g.face(b, a)}
    for _ in range(2):
        seen.update({g.face(b, a) for j in seen for a, b in g.boundary[j]})
    traces = [[(launch(h, s, j), [F()] * len(g.area)) for j in order]]
    for _ in range(3):
        traces.append([bs.pw.iw.wave.advance(g, e, b) for e, b in traces[-1]])
    return {
        "manifest": p.faces["runs"]["level202-r3000"],
        "words": WORDS,
        "Q": receiver(g, traces, tuple(p.reg["panels"]["Q"]["tap"]), 1),
        "S": receiver(g, traces, LINK(7766, 7767), 2),
        "R": receiver(g, traces, LINK(7741, 7743), 2),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, default=str))
