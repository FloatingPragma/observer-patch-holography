"""Enclose the screen-centre comparison at Level 202 with Arb ball arithmetic."""

from functools import cache
from pathlib import Path
import sys

from flint import arb, ctx

HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if (p / "SPEC.md").exists())
sys.path.insert(0, str(LAW))
from opening import prepare  # noqa: E402
from screen import Screen  # noqa: E402

# Use the anchored 0-face Gram matrix. Changing its orientation leaves all lengths unchanged.
ctx.dps = 240
cos_edge = 1 / arb(5).sqrt()
sin_edge = (1 - cos_edge**2).sqrt()
cos_corner = (arb(5).sqrt() - 1) / 4
sin_corner = (1 - cos_corner**2).sqrt()
BASE = (
    (arb(0), arb(0), arb(1)),
    (sin_edge, arb(0), cos_edge),
    (sin_edge * cos_corner, sin_edge * sin_corner, cos_edge),
)


def norm(v):
    return sum(x**2 for x in v).sqrt()


def unit_sum(*vectors):
    vector = tuple(map(sum, zip(*vectors)))
    size = norm(vector)
    return tuple(x / size for x in vector)


@cache
def face(index, level):
    if level == 0:
        assert index == 0
        return BASE
    a, b, c = face(index // 4, level - 1)
    x, y, z = unit_sum(a, b), unit_sum(b, c), unit_sum(c, a)
    return ((a, x, z), (b, y, x), (c, z, y), (x, y, z))[index % 4]


def chord(i, j, level):
    left, right = (unit_sum(*face(k, level)) for k in (i, j))
    return norm([x - y for x, y in zip(left, right)])


def bounds(x, lower, upper):
    assert arb(lower) < x < arb(upper), (lower, x, upper)


def run():
    opening = prepare(202, seed=1503, reverse_priority=True)
    homes = {h: int(opening.address(h)[0]) for h in (13, 26, 30, 47, 51)}
    assert homes == {13: 1, 26: 12, 30: 14, 47: 15, 51: 9}
    # The four actual paid links. Verify the small mesh against the upstream
    # implementation before following only the necessary deep subtriangles.
    pairs = [(47, 26), (26, 13), (47, 30), (30, 51)]
    small = Screen(2).centres()
    for h, k in pairs:
        assert k in opening.near[h]
        i, j = homes[h], homes[k]
        ref = sum((u - v) ** 2 for u, v in zip(small[i], small[j])) ** 0.5
        assert abs(float(chord(i, j, 2)) - ref) < 1e-12

    # P is the supplied MEAN screen-tile area, in Planck units. No physical
    # bulk length is used. screen.py calls its points analysis coordinates.
    area_unit = arb(1631) / 1000
    radius = 2**202 * (5 * area_unit / arb.pi()).sqrt()

    def side(a, b):
        return radius * chord(homes[a], homes[b], 202)

    for (h, k), limits in zip(
        pairs,
        [
            ("1.15356", "1.15357"),
            ("0.96207", "0.96208"),
            ("1.15356", "1.15357"),
            ("1.15356", "1.15357"),
        ],
    ):
        bounds(side(h, k), *limits)
    a, b, c = side(47, 13), side(47, 51), side(13, 51)
    semi = (a + b + c) / 2
    area = (semi * (semi - a) * (semi - b) * (semi - c)).sqrt()
    required = 16 * arb(3).log()
    bounds(area, "1.51308158", "1.51308159")
    bounds(required, "17.57779661", "17.57779662")
    bounds((required / 2).sqrt(), "2.96460761", "2.96460762")
    bounds((required / area).sqrt(), "3.40840383", "3.40840384")
    print("Screen-centre face area lies in (1.51308158, 1.51308159) Planck areas.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    run()
