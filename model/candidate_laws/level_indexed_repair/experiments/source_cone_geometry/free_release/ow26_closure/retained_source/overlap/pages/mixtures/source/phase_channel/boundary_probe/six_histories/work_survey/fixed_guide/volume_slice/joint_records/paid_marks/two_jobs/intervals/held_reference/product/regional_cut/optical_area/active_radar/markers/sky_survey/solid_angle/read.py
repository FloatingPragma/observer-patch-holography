"""Compare three actual returned directions, measured radii and signed radar dates."""

from fractions import Fraction as Q
from itertools import combinations
from math import acos, atan, degrees
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SKY = run_path(str(HERE.parent / "read.py"))
RAD = run_path(str(HERE / "radar.py"))
WORK = run_path(str(RAD["MARK"] / "ranges/work_ruler/read.py"))
PAIRS = tuple(combinations(range(3), 2))
UNIT = 10**13


def pt(x):
    return Q(x), Q(x)


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def minus(a, b):
    return a[0] - b[1], a[1] - b[0]


def mul(a, b):
    ends = [x * y for x in a for y in b]
    return min(ends), max(ends)


def div(a, b):
    assert b[0] > 0
    return mul(a, (1 / b[1], 1 / b[0]))


def sm(*v):
    return sum(x[0] for x in v), sum(x[1] for x in v)


def root(a, k=2):
    assert a[0] >= 0

    def lower(x):
        t = x.numerator * UNIT**k // x.denominator
        lo, hi = 0, 1 << ((t.bit_length() + k - 1) // k)
        while lo < hi:
            m = (lo + hi + 1) // 2
            if m**k <= t:
                lo = m
            else:
                hi = m - 1
        return Q(lo, UNIT)

    return lower(a[0]), lower(a[1]) + Q(1, UNIT)


def mid(x):
    return float(sum(x) / 2)


def det(c):
    x, y, z = c
    return minus(add(pt(1), mul(pt(2), mul(x, mul(y, z)))), sm(*(mul(v, v) for v in c)))


def frame(ds, m, rays):
    def d(i, j):
        return ds[tuple(sorted((i, j)))] if i != j else Q(0)

    q = [d(m, i) for i in rays]
    c = [
        div(pt((q[i] + q[j] - d(rays[i], rays[j])) / 2), root(pt(q[i] * q[j])))
        for i, j in PAIRS
    ]
    return q, c


def omega(c):
    tangent = div(root(det(c)), sm(pt(1), *c))
    return 2 * atan(mid(tangent))


def cap(c):
    # Distance from the origin to the triangular convex hull of the unit
    # rays. The normalised closest point is the best axis of a single port.
    x, y, z = c
    adj = [
        mul(minus(pt(1), u), sm(pt(1), u, minus(pt(0), add(v, w))))
        for u, v, w in ((x, y, z), (y, x, z), (z, x, y))
    ]
    assert all(t[0] > 0 for t in adj)
    cosine2 = div(det(c), sm(*adj))
    return degrees(acos(mid(root(cosine2))))


def geometry(q, source, image, t):
    cos = [add(x, mul(t, minus(y, x))) for x, y in zip(source, image, strict=True)]
    # Units of length can vary. The triple product, hence enclosed volume,
    # stays exactly unchanged at every interpolation parameter.
    gain = root(div(det(source), det(cos)), 6)
    face = [
        mul(
            gain,
            root(minus(pt(q[i] + q[j]), mul(pt(2), mul(root(pt(q[i] * q[j])), c)))),
        )
        for (i, j), c in zip(PAIRS, cos, strict=True)
    ]
    radii = [mul(gain, root(pt(d))) for d in q]
    return [face[0], radii[0], face[1], radii[1], face[2], radii[2]], gain


def surfaces(q, changes):
    faces = {}
    for face in combinations(range(4), 3):
        edges = list(combinations(face, 2))
        a, b, c = (q[e] for e in edges)
        combos = [minus(add(b, c), a), minus(add(a, c), b), minus(add(a, b), c)]
        sixteen = sm(*(mul(q[e], v) for e, v in zip(edges, combos, strict=True)))
        area = div(root(sixteen), pt(4))
        relative = div(
            sm(*(mul(changes[e], v) for e, v in zip(edges, combos, strict=True))),
            sixteen,
        )
        faces[face] = area, mul(area, relative)
    whole = tuple(sm(*(v[i] for v in faces.values())) for i in (0, 1))
    return faces[0, 1, 3], whole


def area_slopes(q, source, image):
    changes = [minus(y, x) for x, y in zip(source, image, strict=True)]
    x, y, z = source
    ddet = mul(
        pt(2),
        sm(
            *(
                mul(minus(mul(b, c), a), d)
                for a, b, c, d in (
                    (x, y, z, changes[0]),
                    (y, x, z, changes[1]),
                    (z, x, y, changes[2]),
                )
            )
        ),
    )
    df = div(mul(pt(-1), ddet), mul(pt(6), det(source)))
    sides = []
    tangent = []
    for (i, j), c, d in zip(PAIRS, source, changes, strict=True):
        term = mul(pt(2), root(pt(q[i] * q[j])))
        edge = minus(pt(q[i] + q[j]), mul(term, c))
        sides.append(edge)
        tangent.append(minus(mul(pt(2), mul(df, edge)), mul(term, d)))

    def table(radials, chords):
        values = (chords[0], radials[0], chords[1], radials[1], chords[2], radials[2])
        return dict(zip(RAD["EDGES"], values, strict=True))

    values = table(list(map(pt, q)), sides)
    rates = table([mul(pt(2 * d), df) for d in q], tangent)
    return [div(change, value) for value, change in surfaces(values, rates)]


def inside(box, values):
    for e, q in zip(RAD["EDGES"], values, strict=True):
        assert box[e][0] < q[0] <= q[1] < box[e][1], (e, box[e], q)


def check():
    load = SKY["load"]
    base = load(SKY["HERE"].parents[2] / "held.json.gz")
    sky = load(RAD["MARK"] / "sky.json.gz")
    z, left, m, right = vs = base["vertices"]
    ro = base["roster"]
    tips = ro[str(m)]["incoming"]
    common = {
        e: tuple(Q(x, 100) for x in bounds) for e, bounds in WORK["BOUNDS"].items()
    }
    for dose in (48, 96):
        records = load(SKY["HERE"] / f"range-{dose}.json.gz")
        present = []
        for name, cuts in records["samples"].items():
            for gate, cut in cuts.items():
                v2, _, _, ds = SKY["survey"](cut, vs, ro, dose)
                page = bytes.fromhex(cut["prefix"][str(m)])
                assert sky["samples"][name][gate + "/15"][str(m)].startswith(page.hex())
                seq = [b for b in page if b % 8 >= 3]
                got = [
                    next((i, b % 8 - 3) for i, b in enumerate(seq, 1) if b // 8 & bit)
                    for bit in (2, 4, 8)
                ]
                target, source = frame(ds, m, [z, left, right])
                _, image = frame(ds, m, tips)
                if len({d for _, d in got}) == 3:
                    assert [d for _, d in got] == [0, 1, 2]
                    present.append((name, int(gate)))
                else:
                    assert len({d for _, d in got}) in (1, 2)
                if name == "00/11 EE" and gate == "40":
                    issue = next(
                        i for i, b in enumerate(page) if b % 8 < 3 and b // 8 & 1
                    )
                    start = sum(x % 8 >= 3 for x in page[:issue])
                    assert [i - start for i, _ in got] == [3, 4, 5]
        assert set(present) == {
            (n, 40) for n in records["samples"] if n.endswith("LL") or n == "00/11 EE"
        } | {("10/01 EE", 43)}
        # Purchases are identical over all source words, calls and controls.
        assert (
            len(
                {
                    tuple(sorted(SKY["survey"](c, vs, ro, dose)[3].items()))
                    for cuts in records["samples"].values()
                    for c in cuts.values()
                }
            )
            == 1
        )
        for i in range(16):
            lengths, _ = geometry(target, source, image, (Q(i, 512), Q(i + 1, 512)))
            inside(common, lengths)
        full, gain = geometry(target, source, image, pt(1))
        inside(RAD["BOXES"], full)
        slope, whole_slope = area_slopes(target, source, image)
        assert slope[0] > 0
        initial, _ = geometry(target, source, image, pt(0))
        final, _ = geometry(target, source, image, pt(Q(1, 32)))

        def face16(values):
            a, b, c = (mul(values[i], values[i]) for i in (0, 2, 4))
            return minus(
                mul(pt(2), sm(mul(a, b), mul(b, c), mul(a, c))),
                sm(mul(a, a), mul(b, b), mul(c, c)),
            )

        face_factor = root(div(face16(final), face16(initial)))
        assert face_factor[0] > Q(1009, 1000)

        def total_area(lengths):
            squares = {e: mul(x, x) for e, x in zip(RAD["EDGES"], lengths, strict=True)}
            return surfaces(squares, {e: pt(0) for e in squares})[1][0]

        total_factor = div(total_area(final), total_area(initial))
        assert whole_slope[1] < -Q(46, 1000) and total_factor[1] < Q(999, 1000)
        print(
            "whole boundary d(log area)/dt",
            mid(whole_slope),
            "whole boundary factor",
            mid(total_factor),
        )
        # Bound the volume available to any radial placement when both chords
        # from Z to the two other targets are below 9/10. Maximise analytically.
        c = pt(Q(27, 100))
        assert max(x[1] for x in image) < c[0]
        u = div(minus(root(add(mul(c, c), pt(8))), c), pt(2))
        norm = minus(add(pt(1), mul(u, u)), mul(pt(2), mul(c, u)))
        volume_cap = div(
            mul(pt(Q(9, 10) ** 3), mul(mul(u, u), root(det(image)))),
            mul(pt(6), mul(norm, root(norm))),
        )
        assert volume_cap[1] < Q(67, 1000) + Q(1, 10000) and volume_cap[1] ** 2 < v2
        print(
            dose,
            "sr source, image, ratio",
            omega(source),
            omega(image),
            omega(image) / omega(source),
            "minimum single-port half-angle",
            cap(source),
            "full-image radial factor",
            mid(gain),
            "admissible fixed-volume d(log face area)/dt",
            mid(slope),
            "face area factor at t=1/32",
            mid(face_factor),
            "all-radii volume ceiling",
            float(volume_cap[1]),
            "surveyed",
            mid(root(pt(v2))),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
