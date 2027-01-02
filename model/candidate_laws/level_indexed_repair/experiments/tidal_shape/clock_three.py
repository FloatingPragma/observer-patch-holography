"""Clock ratios from repeated three-return comparisons. Constructed controls only."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt


ROUTES = ("OAOBOABAO", "OAOBAOBAO", "OABAOAOBO")
WEIGHTS = (3, -4, 1)
EDGES = ("AO", "AB", "BO")


def weighted(values):
    return sum(c * v for c, v in zip(WEIGHTS, values, strict=True))


def signature(route):
    """Undirected counts, ordered pairs and signed number of A to B crossings."""
    assert route[0] == route[-1] == "O"
    legs = [a + b for a, b in zip(route, route[1:])]
    sequence = ["".join(sorted(s)) for s in legs]
    assert set(sequence) <= set(EDGES)
    counts = tuple(sequence.count(e) for e in EDGES)
    before = Counter(combinations(sequence, 2))
    pairs = tuple(before[x, y] for x in EDGES for y in EDGES)
    return counts, pairs, legs.count("AB") - legs.count("BA")


def dot(x, y):
    return sum(a * b for a, b in zip(x, y, strict=True))


def diff(x, y):
    return tuple(a - b for a, b in zip(x, y, strict=True))


def scale(a, x):
    return tuple(a * u for u in x)


ZERO = (0, 0, 0)


def phase(route, position, velocity, shift, frequency, chirp, latency=None):
    """Leg-by-leg retarded endpoints, with optional second-order relay errors."""
    first = second = 0
    for i, j in zip(route, route[1:]):
        edge = diff(position[j], position[i])
        length = isqrt(dot(edge, edge))
        assert length and length**2 == dot(edge, edge)
        start = scale(first, velocity[i])
        first += length
        end = scale(first, velocity[j])
        relative = diff(diff(end, start), diff(shift[i], shift[j]))
        second += Q(dot(edge, relative), length)
        if latency:
            second += latency.get(i + j, 0)
    return frequency * first, frequency * second + chirp * Q(first**2, 2)


def packet(a, b):
    return dict(O=ZERO, A=a, B=b)


def read(*args):
    first, second = zip(*(phase(r, *args) for r in ROUTES))
    assert len(set(first)) == 1
    return Q(weighted(second), 4)


def bracket(position, velocity):
    return dot(position["B"], velocity["A"]) - dot(position["A"], velocity["B"])


def wait_test():
    """Compose the actual leg and wait maps through second order."""
    def measure(route, cycles, overhead, memory):
        t = u = 0
        for k, (i, j) in enumerate(zip(route, route[1:])):
            # A leg is a smooth near-identity map. Distinct directional costs.
            a, b = "OAB".index(i), "OAB".index(j)
            u += t * (a + b) + (a - b) ** 3 + overhead * (i + j == "AB")
            t += a + b
            if k + 2 == len(route):
                continue
            c = "OAB".index(route[k + 2])
            for step in range(cycles):
                u += (a + 3 * b - c) * t + (a + c) ** 2
                t += 1 + a + 2 * b + 3 * c + memory * step**2
        return t, u + 2 * t**2

    def residuals(fixed, memory):
        rows = [list(zip(*(measure(r, n, fixed, memory) for r in ROUTES)))
                for n in range(5)]
        d = [(Q(weighted(first), 4), Q(weighted(second), 4)) for first, second in rows]
        return [(p0, 3*p1 - 3*p2 + p3, p4 - p1 + 3*p2 - 3*p3)
                for p0, p1, p2, p3, p4 in zip(*d)]

    clean = residuals(0, 0)
    hidden = residuals(1, 0)
    assert all(x == y and z == 0 for x, y, z in clean + hidden)
    assert hidden[1][1] == clean[1][1] + 1
    assert any(z != 0 for _, _, z in residuals(0, 1))
    print("Repeatable waits, undetected fixed overhead and changed repeats", clean, hidden)


def delays():
    """Order-one acceleration and station waits during a leg."""
    def measure(route, pos, vel, waits, acc):
        def moved(u, t):
            return diff(scale(t, vel[u]), scale(-Q(t*t, 2), acc[u]))

        first = second = 0
        for n, (i, j) in enumerate(zip(route, route[1:])):
            edge = diff(pos[j], pos[i])
            length = isqrt(dot(edge, edge))
            before = moved(i, first)
            first += length
            second += Q(dot(diff(moved(j, first), before), edge), length)
            if n + 2 < len(route):
                first += waits[j]
        return second

    def result(*args):
        return Q(weighted(measure(r, *args) for r in ROUTES), 4)

    line = packet((1, 0, 0), (2, 0, 0))
    rest = packet(ZERO, ZERO)
    assert result(line, rest, dict(O=0, A=0, B=0), packet((1, 0, 0), ZERO)) == 6
    x, y = (3, 0, 0), (0, 4, 0)
    p = packet(x, y)
    for v in product((-1, 1), repeat=4):
        vel = packet((*v[:2], 0), (*v[2:], 0))
        da, db = v[0], v[3]
        dg = Q(dot(diff(x, y), diff(vel["A"], vel["B"])), 5)
        for o, a, b in product((0, 2, 5), repeat=3):
            q = result(p, vel, dict(O=o, A=a, B=b), rest)
            assert q == bracket(p, vel) + Q(da*(o-a) + db*(b-o) + dg*(a-b), 2)


def check():
    delays()
    wait_test()
    counts, pairs, wind = zip(*(signature(r) for r in ROUTES))
    assert set(counts) == {(4, 2, 2)}
    assert all(weighted(column) == 0 for column in zip(*pairs))
    assert wind == (0, -2, 0) and weighted(wind) == 8
    print("Edge counts, ordered pairs, winding", counts[0], pairs, wind)
    x, y = (3, 0, 0), (0, 4, 0)
    shapes = [(x, y), (x, diff(x, y)), (y, x), (x, scale(2, x))]
    shifts = (packet(ZERO, ZERO), packet((3, -4, 7), (0, 1, -6)))
    trials = 0
    for (a, b), shift, rate, chirp in product(
        shapes, shifts, (1, Q(13, 7)), (-3, 5)
    ):
        for v in product((-1, 0, 1), repeat=4):
            position = packet(a, b)
            velocity = packet((*v[:2], 1), (*v[2:], 2))
            expected = rate * bracket(position, velocity)
            assert read(position, velocity, shift, rate, chirp) == expected
            trials += 1
    print(trials, "rational readings including collinear tips, shear and chirp")
    # A nonrotating expansion along just one axis contaminates a triangle.
    pos, vel = packet(x, y), packet(x, ZERO)
    args = pos, vel, shifts[0], 1, 0
    assert phase("OABO", *args)[1] != phase("OBAO", *args)[1]
    assert read(*args) == 0
    assert read(*args, {"AB": 1, "BA": 1}) == 0
    assert read(*args, {"AB": 1}) == 1
    # Positions and velocities at two dates on an inertial line, and a
    # third probe whose rate prediction is withheld from the first pair.
    for t in (0, 1, 2):
        speed = 1 + t**2
        pos = packet((1, 0, 0), (3 + t, 0, 0))
        v = packet(ZERO, (1, 0, 0))
        first = read(pos, v, shifts[0], speed, 2 * t)
        pos2 = packet((1, 0, 0), (5 + 2*t, 0, 0))
        second = read(pos2, packet(ZERO, (2, 0, 0)), shifts[0], speed, 2*t)
        assert first == -speed and second == 2 * first
        print("Clock and reserved pair", t, first, second)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
