"""Offline integer double description on the fourteen scenarios in PC-091397."""

from itertools import product
from math import gcd, prod

# Setting alphabets in the proposal's order and expected nontrivial counts.
CASES = (
    ("22", "22", 32),
    ("21", "21", 4),
    ("211", "211", 36),
    ("2111", "2111", 144),
    ("31", "31", 36),
    ("22", "21", 8),
    ("22", "211", 24),
    ("22", "31", 24),
    ("22", "221", 160),
    ("22", "32", 80),
    ("31", "221", 96),
    ("211", "311", 144),
    ("31", "311", 144),
    ("21111", "21111", 400),
)


def cases():
    for left, right, count in CASES:
        a, b = list(map(int, left)), list(map(int, right))
        dim = sum(h * k - 1 for h, k in product(a, b))
        trivial = sum(h * k for h, k in product(a, b) if h * k > 1)
        m, n = prod(a), prod(b)
        size = m * n ** len(a) + n * m ** len(b) - m * n
        yield (left + " | " + right, a, b, dim, size, trivial + count, count)


def vertices(a, b):
    """In each order allow every reply independently in each setting block."""
    pairs = list(product(range(len(a)), range(len(b))))
    all_rows = set()
    for first in (0, 1):
        for own in product(*(range(h) for h in (a, b)[first])):
            options = [
                [(own[x], j) for j in range(b[y])]
                if first == 0
                else [(i, own[y]) for i in range(a[x])]
                for x, y in pairs
            ]
            all_rows.update(product(*options))
    return sorted(all_rows)


def coords(a, b, rows):
    free = []
    indices = []
    for pos, (x, y) in enumerate(product(range(len(a)), range(len(b)))):
        for i, j in product(range(a[x]), range(b[y])):
            if i == a[x] - 1 and j == b[y] - 1:
                continue
            free.append((x, y, i, j))
            indices.append((pos, (i, j)))
    return free, [[1] + [int(v[pos] == cell) for pos, cell in indices] for v in rows]


def nontrivial(a, b, positions, ray):
    lowest = dict.fromkeys(product(range(len(a)), range(len(b))), 0)
    for (x, y, _, _), c in zip(positions, ray[1:], strict=True):
        lowest[x, y] = min(lowest[x, y], c)
    return ray[0] + sum(lowest.values()) < 0


def dot(row, vector):
    return sum(vector[i] for i in row)


def combine(a, u, b, v):
    w = tuple(a * x + b * y for x, y in zip(u, v, strict=True))
    k = gcd(*w)
    return tuple(t // k for t in w) if k > 1 else w


def initial(rows, dim):
    """Select independent inequalities and diagonalize their dual generators."""
    fixed = []
    free = [tuple(int(i == j) for i in range(dim)) for j in range(dim)]
    pending = []
    for row in rows:
        pivot = next((v for v in free if dot(row, v)), None)
        if pivot is None:
            pending.append(row)
            continue
        free.remove(pivot)
        if dot(row, pivot) < 0:
            pivot = tuple(-x for x in pivot)
        val = dot(row, pivot)
        for vectors in (free, fixed):
            for i, v in enumerate(vectors):
                vectors[i] = combine(val, v, -dot(row, v), pivot)
        fixed.append(pivot)
    assert not free
    return [(v, ((1 << dim) - 1) ^ (1 << i)) for i, v in enumerate(fixed)], pending


def adjacent(common, incidence):
    """Two rays share an edge iff no third ray lies on all their common cuts."""
    remaining = None
    while common:
        bit = common & -common
        seen = incidence[bit.bit_length() - 1]
        remaining = seen if remaining is None else remaining & seen
        if remaining.bit_count() == 2:
            return True
        common ^= bit
    return False


def double_description(matrix):
    dim = len(matrix[0])
    assert dim >= 3 and all(len(v) == dim and set(v) <= {0, 1} for v in matrix)
    # A row stores the support of a deterministic vertex, including the
    # homogeneous coordinate. A ray carries its set of tight rows as a bit mask.
    rows = sorted(tuple(i for i, w in enumerate(v) if w) for v in matrix)
    rays, pending = initial(rows, dim)
    for step, row in enumerate(pending, dim):
        keep, plus, minus = [], [], []
        for v, mask in rays:
            t = dot(row, v)
            if t:
                (plus if t > 0 else minus).append((v, mask, t))
            if t >= 0:
                keep.append((v, mask if t else mask | (1 << step)))
        if minus:
            incidence = [0] * step
            for i, (_, mask) in enumerate(rays):
                while mask:
                    bit = mask & -mask
                    incidence[bit.bit_length() - 1] |= 1 << i
                    mask ^= bit
            for (u, s, x), (v, t, y) in product(plus, minus):
                common = s & t
                if common.bit_count() >= dim - 2 and adjacent(common, incidence):
                    keep.append((combine(-y, u, x, v), common | (1 << step)))
        rays = keep
    return [v for v, _ in rays]
