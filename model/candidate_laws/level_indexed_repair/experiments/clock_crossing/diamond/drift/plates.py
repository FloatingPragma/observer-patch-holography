"""Equal windows at four corners remove unknown station costs."""

from collections import Counter
from fractions import Fraction
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path


CORNERS = {
    4: "9e92b44bd44400bfed17b4812a908daf999e754fcbba7f0fac3eff6b80906b21",
    202: "dfb7579e9d1ef6d4024a5eca86f0d953e55d3994fe1304aba360f96e0cf2021d",
}
V = run_path(str(Path(__file__).with_name("verify.py")))
M = V["M"]
AXES = ((1, 0), (0, 1), (1, -1))
DIAGONALS = ((1, 1), (2, -1), (-1, 2))


def moment(steps):
    return tuple(sum(u[i]*u[j] for u in steps) for i in range(2) for j in range(2))


def corners(a, b):
    return [tuple(i*x+j*y for x, y in zip(a, b, strict=True))
            for i, j in product((-3, 4), (-2, 2))]


def links(chart):
    arms = []
    for a, b in zip(AXES, DIAGONALS, strict=True):
        quad = [chart[p] for p in corners(a, b)]
        arms.extend((u, quad[i ^ bit]) for i, u in enumerate(quad) for bit in (2, 1))
    return arms


def compare(chart, latest):
    counts = Counter()
    for a, b in zip(AXES, DIAGONALS, strict=True):
        quad = [chart[p] for p in corners(a, b)]
        for i, u in enumerate(quad):
            for bit, length in ((2, 7), (1, 8)):
                v = quad[i ^ bit]
                for h in (6, 7, 8):
                    for k in range(1, V["K"]-2*h+1):
                        out = latest(u, v, k+h)
                        back = latest(v, u, k+2*h)
                        assert out == max(0, k+h-length)
                        assert back == k+2*h-length
                        assert (out >= k) == (back >= k+h) == (h >= length)
                        counts[h, length] += 1
    assert counts == {(h, d): 12*(25-2*h) for h, d in product((6, 7, 8), (7, 8))}
    return sum(counts.values())


def perturbed(delta):
    # The larger of the two norms, squared. Every one-way gap stays
    # in the same integer bracket on the measured sides.
    c = (7 + delta)**2/48
    for steps, length, gap in ((AXES, 7, 7), (DIAGONALS, 4, 8)):
        for x, y in steps:
            g = length**2 * (x*x+x*y+y*y)
            h = length * M["norm"]((x, y))
            d2 = max(g, ((7+delta)*h/8)**2)
            assert (gap-1)**2 < d2 <= gap**2
            assert g <= d2 <= c*g
    return (c-1)/(c+1)


def check():
    assert moment(DIAGONALS) == tuple(3*s for s in moment(AXES))
    assert Fraction(1, 97) < perturbed(Fraction(1, 10**6)) < Fraction(1, 97)+Fraction(1, 10**6)
    assert perturbed(Fraction(1)) == Fraction(1, 7)
    for level in V["SHA"]:
        for rev, data in enumerate(V["load"](level)):
            graph, slots = V["unpack"](data)
            adj = V["D"]["neighbourhood"](graph)
            *basis, _ = M["layout"](adj)
            sites = M["chart"](adj, *basis)
            quads = [corners(a, b) for a, b in zip(AXES, DIAGONALS, strict=True)]
            panel = {p: sites[p] for quad in quads for p in quad}
            latest = V["trace"](slots, panel, ())
            n = compare(panel, latest)
            if not rev:
                raw = decompress(Path(__file__).with_name(f"corners{level}.json.gz").read_bytes())
                assert sha256(raw).hexdigest() == CORNERS[level]
                mounted = json.loads(raw)
                assert mounted["digest"] == data["digest"]
                assert set(map(int, mounted["names"])) == set(panel.values())
                reports = mounted["reports"]
                with_peers = V["trace"](slots, panel, [r[2] for r in reports])
                assert len(V["monitors"](reports, slots, links(panel), with_peers)) == 600
            print(level, rev, n, [[panel[p] for p in quad] for quad in quads])


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
