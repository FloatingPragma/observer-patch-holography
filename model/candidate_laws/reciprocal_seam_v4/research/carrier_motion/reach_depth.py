"""Blind square and fourth-power depth calibration from retained signed flights."""

import json
from fractions import Fraction as Q
from itertools import combinations, pairwise, permutations

from . import seam_flight as flight
from . import seam_ranges as ranges
from .seam_ranges import TWO, ZERO, Box

H = Q(1, 8)


def at(x):
    return Box(Q(x), Q(x))


def total(x):
    return sum(x, ZERO)


def grids(data, home, reverse=False):
    """Strip setting names and incoming order. Retain only the receiver grid."""
    src, dst = (home, "L") if reverse else ("L", home)
    rows = data["trials"][home][src]["means"]
    values = sorted(tuple(row) for row in rows.values())
    waits = [Q(t, data["local_writes_per_unit"][dst]) for t in data["local_waits"][dst]]
    assert all(y - x == H for x, y in pairwise(waits))

    def read(k):
        x = Q(k, data["digits"])
        return Box(x - flight.ERROR, x + flight.ERROR)

    return waits, [[read(x) for x in row] for row in values]


def deblur(t, centre):
    """E[L_k(T) | arrival r] = r(r-centre)^k on the complete h grid."""
    a = at(centre)
    y = t - a
    y2 = y.square()
    return [
        t,
        t * y - at(H**2),
        t * y2 - at(H**2) * (at(3) * y + a),
        t * y2 * y - at(3 * H**2) * (TWO * y2 + a * y) + at(Q(31, 10) * H**4),
    ]


def normal(waits, raw, lead, centre):
    kernel = [deblur(at(t) - lead, centre) for t in waits]
    out = []
    for row in raw:
        moments = [
            total(a * b for a, b in zip(col, row, strict=True))
            for col in zip(*kernel, strict=True)
        ]
        if moments[0].lo <= 0:
            raise ValueError("no calibrated gain")
        out.append(
            ([a / moments[0] for a in row], [a / moments[0] for a in moments[1:]])
        )
    return out


def triplet(rows):
    """Find the sole midpoint plus its two endpoints in the normalized profiles."""
    candidates = []
    for i, (y, _) in enumerate(rows):
        for j, k in combinations([a for a in range(len(rows)) if a != i], 2):
            if all(
                (TWO * x).meets(u + v)
                for x, u, v in zip(y, rows[j][0], rows[k][0], strict=True)
            ):
                candidates.append((i, j, k))
    if len(candidates) != 1:
        raise ValueError("a unique odd intervention cannot be resolved")
    i, j, k = candidates[0]
    x, y = rows[j][1][0], rows[k][1][0]
    if x.meets(y):
        raise ValueError("odd splitting unresolved")
    return (i, j, k) if x.hi < y.lo else (i, k, j)


def modes(u, v, flat):
    if u.hi >= v.lo or u.lo <= flat.hi:
        raise ValueError("nonzero distinct depths are not resolved")
    minus = (u.square() - flat.square()).root()
    plus = (v.square() - flat.square()).root()
    return [(plus - minus) / TWO, (plus + minus) / TWO]


def recover(rows, flat, centre):
    mid, lo, hi = triplet(rows)
    even = rows[mid][1]
    odd = [(a - b) / TWO for a, b in zip(rows[hi][1], rows[lo][1], strict=True)]
    spread = (even[1] - even[0].square()).root()
    if odd[0].lo <= 0:
        raise ValueError("zero odd gain")
    middle = odd[1] / (TWO * odd[0])
    radius2 = odd[2] / odd[0] - at(3) * middle.square()
    if radius2.lo <= 0:
        raise ValueError("positive odd separation unresolved")
    radius = radius2.root()
    z = at(centre)
    a = z + even[0]
    b = z + middle
    square = modes(a - spread, a + spread, flat)
    fourth = modes(b - radius, b + radius, flat)
    return square, fourth, odd[0] / radius, (mid, lo, hi), b * odd[0]


def calibrate(data, home, reverse=False):
    clock, rho = flight.one_way(data, home)
    lead = Box(*clock)
    if reverse:
        lead = ZERO - lead
    flat = Box(*rho)
    origin = round(2 * float(flat.hi) + 0.5) * Q(1, 2)
    x, y = grids(data, home, reverse)
    rows = normal(x, y, lead, origin)
    return recover(rows, flat, origin), rows, origin


def forecast(fit, rho):
    a, b = fit[0]
    c, d = fit[1]

    def distance(x):
        return (rho.square() + x.square()).root()

    e = (distance(b - a) + distance(b + a)) / TWO
    o = TWO * fit[4] / (distance(d + c) + distance(d - c))
    return [rho, distance(a), distance(b), e, e - o, e + o]


def compare(fit, peers):
    found = [
        p
        for p in permutations(range(len(peers)))
        if all(a.meets(peers[j]) for a, j in zip(fit, p, strict=True))
    ]
    return len(found)


def refine(data, fit):
    """Use only the three remaining first-link scans, in centroid order."""
    _waits, raw = grids(data, "R")
    distances = []
    for i, row in enumerate(raw):
        if i in fit[3]:
            continue
        x, r = flight.extract(
            [int((b.lo + flight.ERROR) * data["digits"]) for b in row],
            data["local_waits"]["R"],
            data["local_writes_per_unit"]["R"],
            data["digits"],
        )
        distances.append(Box(x - r, x + r))
    v, a, b = sorted(distances, key=lambda z: z.lo)
    assert v.hi < a.lo and a.hi < b.lo
    lead = Box(*flight.one_way(data, "R")[0])

    def depth(t):
        return ((t - v) * (t + v - TWO * lead)).root()

    q = [depth(a), depth(b)]
    assert all(x.meets(y) for x, y in zip(q, fit[0], strict=True))
    return [
        Box(max(x.lo, y.lo), min(x.hi, y.hi)) for x, y in zip(q, fit[0], strict=True)
    ]


def pose(data, fit, squares):
    def anchors(k):
        a = ranges.scan(data, "L" + k)
        b = ranges.scan(data, k + "L")
        return (a + b) / TWO, (a - b) / TWO

    d, dr = anchors("R")

    def solve(k):
        u, lead = anchors(k)
        v = ranges.scan(data, "R" + k) + dr - lead
        x = (u.square() + d.square() - v.square()) / (TWO * d)
        return x, u.square() - x.square(), lead

    x, xx, dx = solve("X")
    y, yy, dy = solve("Y")

    def observed(key, lead):
        ticks = [Q(j, 8) for j in data["marks_eighths"]]
        raw = [
            Box(t - ranges.EPS, t + ranges.EPS)
            for t in [Q(j, data["digits"]) for j in data["scans"][key]]
        ]
        return normal(ticks, [raw], lead, 6)[0][1][0] + at(6)

    direct = observed("XY", dy - dx)
    candidates = []
    valid = []
    for swap in range(2):
        h = squares[swap]
        k = squares[1 - swap]
        t = (xx - h.square()).root()
        u = (yy - k.square()).root()
        for reflect in (False, True):
            v = ZERO - u if reflect else u
            base = ((x - y).square() + (t - v).square()).root()
            same, opposite = forecast(fit, base)[-2:]
            if same.meets(direct):
                valid.append((h, k, t, v, same, opposite, 1))
            if opposite.meets(direct):
                valid.append((h, k, t, v, opposite, same, -1))
            candidates.append(
                {
                    "swap": swap,
                    "reflect": reflect,
                    "yX": t.export(),
                    "yY": v.export(),
                    "base": base.export(),
                    "same": same.export(),
                    "opposite": opposite.export(),
                }
            )
    if len(valid) != 1:
        raise ValueError("XY does not select one placement")
    h, k, t, v, principal, turned, polarity = valid[0]
    # All S readings are still sealed at this point.
    reserved = {}

    def check(name, pred, obs):
        if not pred.meets(obs):
            raise ValueError("held " + name + " fails")
        reserved[name] = {"predicted": pred.export(), "observed": obs.export()}

    check("YX", principal, observed("YX", dx - dy))
    check("XYflip", turned, observed("XYflip", dy - dx))
    for name, a, b, l in [("X", x, xx, dx), ("Y", y, yy, dy)]:
        check(
            name + "R",
            ((d - a).square() + b).root() + dr - l,
            ranges.scan(data, name + "R"),
        )
    # S is a new planar marker of the second experiment, unrelated
    # to the scan fixture S in the first experiment.
    s, ss, ds = solve("S")
    r = ss.root()
    check("SR", ((d - s).square() + ss).root() + dr - ds, ranges.scan(data, "SR"))

    def delay(a, b, c, g):
        return ((a - s).square() + (b - g).square() + c.square()).root()

    sx = ranges.scan(data, "SX") + ds - dx
    sides = [u for u in (r, ZERO - r) if delay(x, t, h, u).meets(sx)]
    if len(sides) != 1:
        raise ValueError("S side unresolved")
    sy = sides[0]
    check("XS", delay(x, t, h, sy) + ds - dx, ranges.scan(data, "XS"))
    radius = delay(y, v, k, sy)
    check("YS", radius + ds - dy, ranges.scan(data, "YS"))
    check("SY", radius + dy - ds, ranges.scan(data, "SY"))
    z = at(polarity) * k
    det = d * (t * z - v * h)
    points = {"R": (d, ZERO, ZERO), "X": (x, t, h), "Y": (y, v, z), "S": (s, sy, ZERO)}
    return {
        "direct": direct.export(),
        "candidates": candidates,
        "point_if_matched": {k: [a.export() for a in row] for k, row in points.items()},
        "six_signed_volume_if_matched": det.export(),
        "reserved": reserved,
    }


def variation(depth, divisor):
    # At p=128 the zero-frequency values are cosh(128a) and
    # sinh(128c)/128 respectively. Bound exp by a positive partial sum.
    x = 128 * depth.lo
    t = y = Q(1)
    for i in range(1, 217):
        t = t * x / i
        y += t
    return (y - 1) // (2 * divisor)


def duplicate_sources():
    """Counterfactual regular-plane follow-up. Deliver the same controller
    at both fixtures. Only this forward calculation reads the preparation key.
    """
    import numpy as np
    from scipy.special import j0, roots_legendre

    from . import seam_flight_source as apparatus
    from . import seam_ranges_source as source

    shift, rho, _ = apparatus.PAIRS["S"]
    e, w = roots_legendre(1024)
    mu, v = roots_legendre(352)
    e = (1 + e) * 64
    q = e[:, None] * (1 + mu) / 2
    p = np.sqrt(e[:, None] ** 2 - q**2)
    base = j0(rho * p) * v / 2
    radial = 64 * w * e * np.sinc(e / (16 * np.pi)) ** 12
    out = {}
    for name in ("X", "Y"):
        knob = source.CONFIG[name][2]
        scans = []
        for s, gain in ((1, 5 / 8), (-1, 7 / 8)):
            kernel = np.cos(knob * q) ** 2 + s * np.sin(knob * q) ** 2
            mix = radial * np.sum(base * kernel, axis=1)
            y = 2 * gain * np.sin((apparatus.SCANS[2:] / 8 - shift)[:, None] * e) @ mix
            scans.append(np.rint(y * 10**7).astype(int).tolist())
        out[name] = scans
    return out


def duplicates(data, options):
    clock = Box(*flight.one_way(data, "S")[0])
    ticks, _ = grids(data, "S")
    result = {}
    for tag, rows in duplicate_sources().items():
        raw = [
            [Box(Q(v, 10**7) - flight.ERROR, Q(v, 10**7) + flight.ERROR) for v in row]
            for row in rows
        ]
        mean = normal(ticks[2:], raw, clock, 0)
        z = (mean[1][1][1] - mean[0][1][1]) / at(4)
        fits = [j for j, x in enumerate(options) if z.meets(x)]
        if len(fits) != 1:
            raise ValueError("duplicated setting unresolved")
        result[tag] = {
            "fixture": "LS",
            "ticks_eighths": list(range(21, 44)),
            "signed_means_times_ten_million": rows,
            "moment": z.export(),
            "fourth_index": fits[0],
        }
    return result


def make():
    data = json.loads(flight.DATA.read_bytes())
    f, _records, centre = calibrate(data, "R")
    ref = refine(data, f)
    pos = pose(json.loads(ranges.INPUT.read_bytes()), (ref, *f[1:]), ref)
    output = []
    for home in ("R", "S"):
        rho = Box(*flight.one_way(data, home)[1])
        pred = forecast(f, rho)
        for back in (False, True):
            clock = Box(*flight.one_way(data, home)[0])
            if back:
                clock = ZERO - clock
            t, y = grids(data, home, back)
            rows = normal(t, y, clock, centre)
            received = [at(centre) + x[1][0] for x in rows]
            output.append(
                {
                    "home": home,
                    "reverse": back,
                    "predicted": [a.export() for a in pred],
                    "read": [a.export() for a in received],
                    "matches": compare(pred, received),
                }
            )
    assert all(o["matches"] == 1 for o in output)
    return {
        "sha256": flight.digest(flight.DATA),
        "ranges_sha256": flight.digest(ranges.INPUT),
        "scope": "Calculated regular plane flights. R forward unlabeled. Transfer of one unknown filter palette. Point assignment requires matching of the two channels.",
        "weighted_product": f[4].export(),
        "duplicated_regular_followup": duplicates(
            data, [f[2] * x.square() for x in f[1]]
        ),
        "same_setting_test_if_gain_transfers": [
            (f[2] * x.square()).export() for x in f[1]
        ],
        "variation_floor_big_square": variation(ref[1], 1),
        "variation_floor_big_fourth": variation(f[1][1], 128),
        "square": [x.export() for x in f[0]],
        "fourth": [x.export() for x in f[1]],
        "relative_gain": f[2].export(),
        "triplet": list(f[3]),
        "refined": [x.export() for x in ref],
        "position": pos,
        "checks": output,
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1))
