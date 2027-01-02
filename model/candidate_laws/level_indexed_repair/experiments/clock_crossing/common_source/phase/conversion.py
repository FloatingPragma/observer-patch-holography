"""What nine local return ratios fix under positive directed contact prices."""

from collections import Counter
from fractions import Fraction
from itertools import pairwise
from pathlib import Path
from runpy import run_path


F = run_path(str(Path(__file__).with_name("flights.py")))
ROOTS = (8, 38, 42)
# Each row orders launches by the reader's inner, middle and outer roles.
ROLES = {21: (38, 42, 8), 65: (42, 8, 38), 3: (8, 38, 42)}
SIX = {0, 8, 36, 38, 42, 92}


def infer(ratios, anchor=1):
    """Solve using only local ratios. Normalize the first interval at 21."""
    a, b = {}, {}
    for u, (inner, middle, outer) in ratios.items():
        a[u] = middle - inner
        b[u] = outer - middle
    if anchor <= 0 or min(*a.values(), *b.values()) <= 0:
        raise ValueError("The later gaps must increase strictly in role order")
    p = {21: Fraction(anchor)}
    p[3] = p[21]*a[21]/b[3]
    p[65] = p[3]*a[3]/b[65]
    i = {u: p[u]*ratios[u][0] for u in ROLES}
    d = p[65]*a[65] - p[21]*b[21]
    f = {
        3: p[3]*a[3] - p[21] - i[21],
        21: p[21]*a[21] - p[65] - i[65] - d,
        65: p[65]*a[65] - p[3] - i[3] - d,
    }
    out = (p[21], p[3], p[65], i[21], i[3], i[65], f[3], f[21], f[65], d)
    if min(out) <= 0:
        raise ValueError("Nonpositive group cost")
    return out


def both(*path):
    return set(pairwise(path)) | set(pairwise(reversed(path)))


GROUPS = (
    both(21, 36), both(3, 0, 7, 16) | both(7, 18, 9),
    both(65, 92, 127, 164) | both(127, 94),
    both(21, 38), both(3, 8), both(65, 42),
    both(19, 8, 21), both(38, 23, 40, 65), both(42, 25, 10, 3), both(10, 23),
)


def decompose(path):
    """A missing or unequally used directed link gives an explicit free price."""
    terms = Counter(pairwise(path))
    out = []
    for group in GROUPS:
        values = {terms.pop(edge, 0) for edge in group}
        if len(values) != 1:
            return None
        out.append(values.pop())
    return None if terms else out


def price(terms, costs):
    return sum(a*b for a, b in zip(terms, costs, strict=True))


def check_routes(raw):
    """Check all six difference identities before assigning any prices."""
    p, inner, rise, gain = {}, {}, {}, {}
    for u, roles in ROLES.items():
        first, later = [], []
        for r in roles:
            a, b = raw[u][r]
            first.append(Counter(pairwise(a[-1])))
            later.append(Counter(pairwise(b[-1])))
        assert first[0] == first[1] == first[2]
        p[u] = first[0]
        inner[u] = later[0]
        assert later[2] > later[1] > later[0]
        rise[u] = later[1] - later[0]
        gain[u] = later[2] - later[1]
    f3, f21, f65, d = map(Counter, GROUPS[6:])
    assert rise[3] == p[21] + inner[21] + f3 == gain[65]
    assert rise[21] == p[65] + inner[65] + f21 + d == gain[3]
    assert rise[65] == p[3] + inner[3] + f65 + d == gain[21] + d
    assert tuple(p[u] for u in (21, 3, 65)) == tuple(map(Counter, GROUPS[:3]))
    assert tuple(inner[u] for u in (21, 3, 65)) == tuple(map(Counter, GROUPS[3:6]))


def calibrate(who=8):
    menu = F["load"](F["RACE"] / "rotation/launches.json.gz",
                     "8a170cc0169558e9b8ac793250f877b07ab849ce2d49ffbf9d254661a43c1534")
    _, sites, roster, shots = menu[F["A"]]
    roster = {int(k): v for k, v in roster.items()}
    graph = {u: roster[u][0] for u in sites}
    meters = [F["Grid"](F["Meter"](graph, v), 9) for v in (None, who)]
    raw = {u: {} for u in ROLES}
    for launch in ROOTS:
        readings = F["snapshots"](launch, shots[str(launch)][0], roster, meters)
        path, series = zip(*readings, strict=True)
        for u in ROLES:
            ids = [j for j, v in enumerate(path) if j and v == u][:3]
            assert len(ids) == 3
            intervals = []
            for x, y in pairwise(ids):
                leg = path[x:y+1]
                plain, extra = [m.closed(series[y][k] - series[x][k])
                                for k, m in enumerate(meters)]
                assert plain == y-x and extra == leg[1:].count(who)
                reports = sum(v in SIX for v in leg[1:])
                wait = 2*sum(t == (40, 23, 38) for t in zip(leg, leg[1:], leg[2:]))
                intervals.append((plain, plain + extra, 1, reports, plain + wait, leg))
            raw[u][launch] = intervals

    def ratios(index):
        return {u: tuple(Fraction(raw[u][r][1][index], raw[u][r][0][index])
                         for r in roles) for u, roles in ROLES.items()}

    # Anchor both instruments with the first gap at 21. Check every group
    # directly, including groups containing more than one pair of directions.
    check_routes(raw)
    assert sum(map(len, GROUPS)) == len(set.union(*GROUPS))
    costs = []
    for j in (0, 1):
        table = infer(ratios(j), raw[21][8][0][j])
        assert table == tuple(sum(1 + j*int(v == who) for v, _ in g) for g in GROUPS)
        for panel in raw.values():
            for intervals in panel.values():
                for interval in intervals:
                    assert price(decompose(interval[-1]), table) == interval[j]
        costs.append(table)
    for j in (2, 3, 4):
        try:
            infer(ratios(j))
        except ValueError:
            continue
        raise AssertionError(("control fits", j, ratios(j)))
    return costs


def check():
    plain, extra = calibrate()
    roster, setups = F["load"](F["RACE"] / "rotation/matched.json.gz",
                               "25e3bbf4d0e3856dc0286f52ac0a65e004cb60f5bf0bc05b84366276253e90ea")
    roster = {int(k): v for k, v in roster.items()}
    counts = Counter()
    for key in ("98", "98,7", "98,98", "98,129", "98,166"):
        starts, shots = setups[key]
        assert len(shots) == 33 and all("8" not in w for w in starts)
        for root, (words, marks) in shots.items():
            path = [v for v, _ in F["snapshots"](int(root), words, roster, ())]
            counts["shots"] += 1
            for u in ROLES:
                ids = [j for j, v in enumerate(path) if j and v == u][:3]
                assert len(ids) == 3
                for k, (x, y) in enumerate(pairwise(ids)):
                    terms = decompose(path[x:y+1])
                    if terms is None:
                        counts["free"] += 1
                        continue
                    steps = price(terms, plain)
                    credits = price(terms, extra) - steps
                    assert steps == y-x
                    m = marks[str(u)][0]
                    assert credits == max(54, m[k+1]) - max(54, m[k])
                    counts["covered"] += 1
                    counts["positive"] += int(credits > 0)
                    counts["crossing"] += int(terms[-1] > 0)
    return dict(counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
