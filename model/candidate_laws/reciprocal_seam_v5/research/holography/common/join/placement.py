"""A rational joint order witness. The coordinates are a fit, never detector input."""

from itertools import combinations
from math import comb

UNIT = 10**9
MARGIN = 9000
HORIZON = 10**14
CUT = -10
PARENT = 15000
X = 1510014976
# x,y,z,t (home). First seven have all productive records, remaining rows only the home.
KEYS = (
    1597151118,
    1597151106,
    1597151119,
    1597151113,
    1565594273,
    1565594284,
    1565594275,
    X,
    *(
        1597150000 + k
        for k in [785, 787, 790, 796, 1104, 1105, 1107, 1112, 1114, 1115, 1117]
    ),
)
ROWS = (
    (0, 0, 0, 0),
    (528468354, 688966793, -192110476, 110686319),
    (418205478, -683793805, 597920858, 0),
    (418172427, -535266776, -733825320, 0),
    (3727208784719, 170774960, -817535, 0),
    (3726417765709, 782508572, -922683, 0),
    (3728000010566, -440694333, -737312, 0),
    (4227887050704, 3700787299176, 2317389, 3660167254389),
    (201840481, 1161875783, 43415999, 407517206),
    (-331062479, 1563978775, -288207655, 727080405),
    (364489330, -641833619, -1217303753, 422840918),
    (-126069921, 342614302, -1182981647, 873660981),
    (-194258040, 3614347387, 19092624, -1161630045),
    (1931000000, 3097000000, 21000000, -784000000),
    (544197293, 2664690959, 1447612864, -1456895951),
    (325993902, -1556072158, -3021841378, -507115226),
    (-240853562, -5336389835, -1278464174, -3059930465),
    (981139129, -1135640590, -1912555988, -437642775),
    (-154949112, -1311181978, 3509702055, -2151389426),
)


def d2(a, b):
    return sum((x - y) ** 2 for x, y in zip(a[:3], b[:3], strict=True))


def verify(arrivals, stops, rows=ROWS):
    """Expand the counted chain formula, using only squared integer endpoints."""
    assert __debug__ and len(rows) == len(arrivals) == len(KEYS) == 19
    assert len(stops) == 7 and all(len(r) == 7 for r in arrivals)
    assert 2 * 14000**2 * UNIT < MARGIN * HORIZON
    end = [*stops, *([0] * 12)]
    comparable = sum(comb(e + 1, 2) for e in end)
    events = sum(end) + len(end)
    windows = 0
    for i, (p, counts) in enumerate(zip(rows, arrivals, strict=True)):
        assert -9 * UNIT < p[3] and p[3] + end[i] * UNIT < 14000 * UNIT
        gap = (PARENT + CUT - 1 - end[i]) * UNIT - p[3]
        assert gap > 0 and sum(x * x for x in p[:3]) < gap * gap
        for j, t in enumerate(counts):
            if i == j:
                assert t == 0
                continue
            assert 0 < t <= stops[j]
            q = rows[j]
            diff = t * UNIT + q[3] - p[3]
            lo, hi = diff - UNIT + MARGIN, diff - MARGIN
            if not (hi > 0 and max(0, lo) ** 2 < d2(p, q) < hi**2):
                raise ValueError((KEYS[i], KEYS[j], t))
            windows += 1
            n = min(end[i] + 1, stops[j] + 1 - t)
            comparable += n * (stops[j] + 1 - t) - comb(n, 2)
    for a, b in combinations(rows, 2):
        assert (abs(a[3] - b[3]) + MARGIN) ** 2 < d2(a, b)
        assert d2(a, b) > (UNIT // 50) ** 2
    return {
        "keys": KEYS,
        "coordinates": rows,
        "denominator": UNIT,
        "margin_numerator": MARGIN,
        "horizon": HORIZON,
        "cut": CUT,
        "parent_radius": PARENT,
        "oriented_windows": windows,
        "events": events,
        "comparable": comparable,
        "incomparable": comb(events, 2) - comparable,
    }


def witnesses(arrivals, field_rows):
    """Choose 18 private separators and one interior ball per tag on the common cut."""
    from math import isqrt

    err = 2_000
    assert 14000**2 * UNIT < err * HORIZON
    radius = 1
    used = []
    choices = {}
    for i in field_rows:
        a = ROWS[i]
        r = a[3] - CUT * UNIT
        start = len(used)
        used.append(a[:3])
        exclude = []
        for j, b in enumerate(ROWS):
            if i == j:
                continue
            last = arrivals[i][j] - 1 if j < 7 else 0
            assert last >= 0
            s = b[3] + (last - CUT) * UNIT
            # Move away from j. Extra integer precision controls division error.
            divisor = isqrt(d2(a, b) * UNIT**2)
            centre = tuple(
                x + (x - y) * (r - 4_000) * UNIT // divisor
                for x, y in zip(a[:3], b[:3], strict=True)
            )
            while any(d2(centre, p) <= (2 * radius) ** 2 for p in used):
                centre = (*centre[:2], centre[2] + 3)
            assert d2(centre, a) < (r - err - radius) ** 2
            assert d2(centre, b) > (s + err + radius) ** 2
            used.append(centre)
            exclude.append((b, s + err + radius))
        # A private cell can exclude many target diamonds at once.
        masks = [
            sum(1 << k for k, (b, maxgap) in enumerate(exclude) if d2(p, b) > maxgap**2)
            for p in used[start:]
        ]
        chosen = next(
            inds
            for n in range(1, 20, 2)
            for inds in combinations(range(19), n)
            if all(any(masks[l] & (1 << k) for l in inds) for k in range(18))
        )
        choices[str(KEYS[i])] = list(chosen)
    minimum = min(d2(p, q) for p, q in combinations(used, 2))
    assert minimum > (2 * radius) ** 2 and len(used) == 19 * len(field_rows)
    return {
        "candidates": len(used),
        "active": sum(map(len, choices.values())),
        "chosen": choices,
        "separators": 18 * len(field_rows),
        "minimum_squared_numerator": minimum,
        "radius_numerator": radius,
        "conformal_error_numerator": err,
    }
