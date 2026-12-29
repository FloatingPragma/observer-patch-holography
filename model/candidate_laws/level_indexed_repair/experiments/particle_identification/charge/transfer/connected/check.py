"""Classify all compact grounded ternary meters on two Level 202 rectangles."""

from collections import Counter
from heapq import heappop, heappush
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[6] / "experiments/mamenas_visser_formation"))
from reader import peer  # noqa: E402

LEVEL, DEPTH, PREFIX = 202, 13, 180
WIDTH = 2**DEPTH
SMALL = (3212, 3407, 1558, 2314)
LARGE = (3148, 3471, 1494, 2378)
# Down = 1 on lane 0, up = 0 on lane 1.
SEEDS = ((0, 3261, 1618, 27), (1, 3358, 2265, 9))


def physical(d, x, y):
    """Descend by the centroid of the up/down unit triangle in integer thirds."""
    p, q = 3 * x + 1 + d, 3 * y + 1 + d
    width, h = 3 * WIDTH, PREFIX
    for _ in range(DEPTH):
        width //= 2
        a = 2 * width - p - q
        assert min(a, p, q) > 0
        if a > width:
            child = 0
        elif p > width:
            child, p, q = 1, q, a
        elif q > width:
            child, p, q = 2, a, p
        else:
            child, p, q = 3, width - a, width - p
        h = 4 * h + child
    assert 3 < h < 4**LEVEL // 2**53
    return 2 * h + 1 - d


def neighbours(d, x, y):
    step = 1 if d else -1
    return (1 - d, x, y), (1 - d, x + step, y), (1 - d, x, y + step)


def collector_sites(box):
    """Locate all physical holes in the rectangle and its one-cell rim."""
    x0, x1, y0, y1 = box
    holes = [set(), set()]

    def visit(depth, h, a, b, c):
        if (
            max(a[0], b[0], c[0]) < x0 - 1
            or min(a[0], b[0], c[0]) > x1 + 2
            or max(a[1], b[1], c[1]) < y0 - 1
            or min(a[1], b[1], c[1]) > y1 + 2
        ):
            return
        if depth == 0:
            x = min(a[0], b[0], c[0])
            y = min(a[1], b[1], c[1])
            d = a[0] + b[0] + c[0] - 3 * x - 1
            assert d in (0, 1) and h % 257 == 139
            assert physical(d, x, y) // 2 == h
            holes[d].add((x, y))
            return
        ab = ((a[0] + b[0]) // 2, (a[1] + b[1]) // 2)
        bc = ((b[0] + c[0]) // 2, (b[1] + c[1]) // 2)
        ca = ((c[0] + a[0]) // 2, (c[1] + a[1]) // 2)
        for digit, triple in enumerate(
            ((a, ab, ca), (b, bc, ab), (c, ca, bc), (ab, bc, ca))
        ):
            child = 4 * h + digit
            start = child * 4 ** (depth - 1)
            if (139 - start) % 257 < 4 ** (depth - 1):
                visit(depth - 1, child, *triple)

    visit(DEPTH, PREFIX, (0, 0), (WIDTH, 0), (0, WIDTH))
    return holes


def add(first, second):
    """Vectors over F3 as bit sets of coefficients +1 and -1."""
    a, b = first
    c, d = second
    zero1, zero2 = ~(a | b), ~(c | d)
    return (a & zero2) | (zero1 & c) | (b & d), (b & zero2) | (zero1 & d) | (a & c)


class Equations:
    def __init__(self):
        self.basis = {}

    def impose_zero(self, row):
        while row[0] | row[1]:
            a, b = row
            k = (a | b) & -(a | b)
            if k not in self.basis:
                self.basis[k] = row if a & k else (b, a)
                return
            c, d = self.basis[k]
            row = add(row, (d, c) if a & k else (c, d))


def dimensions(box, d, holes):
    """Rank among undetermined equation values H at physical collectors."""
    x0, x1, y0, y1 = box
    xs = range(x0, x1 + 2) if d else range(x1, x0 - 2, -1)
    ys = range(y0, y1 + 2) if d else range(y1, y0 - 2, -1)
    count, equations = 0, Equations()
    zero = (0, 0)
    previous = [zero] * len(xs)
    for y in ys:
        row = []
        for i, x in enumerate(xs):
            minus, plus = add(previous[i], row[-1] if row else zero)
            if (x, y) in holes[1 - d]:
                plus |= 1 << count
                count += 1
            value = plus, minus
            if i == len(xs) - 1 or y == ys[-1] or (x, y) in holes[d]:
                equations.impose_zero(value)
                value = zero
            row.append(value)
        previous = row
    return count, len(equations.basis)


def triangle(d, x, y, size):
    step = 1 if d else -1
    terms = {(x, y): 1}
    for _ in range(size - 1):
        nxt = Counter()
        for (i, j), n in terms.items():
            nxt[i, j] += n
            nxt[i + step, j] += n
            nxt[i, j + step] += n
        terms = {k: n % 3 for k, n in nxt.items() if n % 3}
    return {(d, i, j): v for (i, j), v in terms.items()}


def verify_mode(seed):
    d, x, y, size = seed
    support = triangle(*seed)
    rim = {v for u in support for v in neighbours(*u)}
    defects = {u for u in rim if sum(support.get(v, 0) for v in neighbours(*u)) % 3}
    step = 1 if d else -1
    assert defects == {
        (1 - d, x, y),
        (1 - d, x + step * size, y),
        (1 - d, x, y + step * size),
    }
    assert all(physical(*u) // 2 % 257 != 139 for u in support)
    assert all(physical(*u) // 2 % 257 == 139 for u in defects)
    for u in support.keys() | rim:
        station = physical(*u)
        home, lane = divmod(station, 2)
        contacts = set()
        for side in range(3):
            dest, back = peer({}, LEVEL, home, side)
            assert peer({}, LEVEL, dest, back) == (home, side)
            contacts.add(2 * dest + 1 - lane)
        assert contacts == {physical(*v) for v in neighbours(*u)}
    return support


def working_route(holes):
    """Construct a path on this actual working sheet; audit every used contact."""
    start, target = (seed[:3] for seed in SEEDS)
    x0, x1, y0, y1 = SMALL

    def height(v):
        d, x, y = v
        return 2 * (x + y) + d

    queue = [(abs(height(start) - height(target)), 0, start)]
    via = {start: (0, None)}
    while queue:
        _, negative_steps, u = heappop(queue)
        steps = -negative_steps
        if steps != via[u][0]:
            continue
        if u == target:
            break
        for v in neighbours(*u):
            d, x, y = v
            if not (x0 <= x <= x1 and y0 <= y <= y1) or (x, y) in holes[d]:
                continue
            if v in via and via[v][0] <= steps + 1:
                continue
            via[v] = (steps + 1, u)
            heappush(
                queue, (steps + 1 + abs(height(v) - height(target)), -steps - 1, v)
            )
    assert target in via
    u = target
    while u != start:
        prev = via[u][1]
        home, lane = divmod(physical(*u), 2)
        nxt, other_lane = divmod(physical(*prev), 2)
        assert lane != other_lane and home % 257 != 139 and nxt % 257 != 139
        assert nxt in {peer({}, LEVEL, home, k)[0] for k in range(3)}
        u = prev
    return via[target][0]


def countercase():
    # Ground all cells except an induced twelve-cycle. A meter on this
    # calibration graph CAN keep its sign on one edge of either sign.
    cycle = [
        (1, 4, 4),
        (0, 4, 4),
        (1, 3, 4),
        (0, 3, 4),
        (1, 2, 4),
        (0, 2, 5),
        (1, 2, 5),
        (0, 2, 6),
        (1, 2, 6),
        (0, 3, 6),
        (1, 3, 5),
        (0, 4, 5),
    ]
    values = {u: (1, 1, 2, 2)[i % 4] for i, u in enumerate(cycle)}
    holes = [
        {(x, y) for x in range(9) for y in range(9) if (d, x, y) not in values}
        for d in (0, 1)
    ]
    for d in (0, 1):
        n, rank = dimensions((1, 7, 1, 7), d, holes)
        assert n - rank == 1
    assert all(sum(values.get(v, 0) for v in neighbours(*u)) % 3 == 0 for u in cycle)
    assert {
        values[u] for u in cycle for v in neighbours(*u) if values[u] == values.get(v)
    } == {1, 2}


def main():
    assert (139 - PREFIX * 4**DEPTH) % 257 == 88
    supports = [verify_mode(seed) for seed in SEEDS]
    assert [len(mode) for mode in supports] == [216, 36]
    assert all(
        Counter(mode.values()) == {1: len(mode) // 2, 2: len(mode) // 2}
        for mode in supports
    )
    joint = supports[0] | supports[1]
    assert all(v not in joint for u in joint for v in neighbours(*u))
    holes = collector_sites(LARGE)
    expected = (((556, 555), (602, 601)), ((1087, 1086), (1153, 1152)))
    for box, target in zip((SMALL, LARGE), expected, strict=True):
        x0, x1, y0, y1 = box
        assert all(x0 <= x <= x1 and y0 <= y <= y1 for d, x, y in joint)
        observed = tuple(dimensions(box, d, holes) for d in (0, 1))
        assert observed == target
        print(
            f"{x1 - x0 + 1} by {y1 - y0 + 1}: up and down (unknowns, rank) = {observed}"
        )
    print("Working contacts between the two seed registers:", working_route(holes))
    countercase()
    print("Physical seed registers:", *(physical(d, x, y) for d, x, y, _ in SEEDS))
    print(
        "Two same-sheet modes, 252 charged sites, zero internal charged edges. Artificial cycle detects both signs."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
