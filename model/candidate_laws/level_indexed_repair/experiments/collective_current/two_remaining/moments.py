"""Local moments of stock shortfalls, with no receiving counts at the targets."""

from collections import Counter, defaultdict
from functools import cache
import gzip
from itertools import combinations_with_replacement
import json
from pathlib import Path
from runpy import run_path
from typing import NamedTuple


HERE = Path(__file__).resolve().parent
sample = run_path(str(HERE / "moments_run.py"))
grid = sample["region"]["region"]["grid"]
DIRECTIONS = ((1, 0), (0, 1), (-1, -1))


@cache
def neighbours(level, u):
    row = (grid["door"](level, u, k)[0] for k in range(3))
    return tuple(-1 if grid["drains"](level, v) else v for v in row)


def regular(near, x):
    """Develop three contact rings. Refuse a fold or a missing contact."""
    xy = {x: (0, 0)}
    rotation = {x: 0}
    front = [x]
    for _ in range(3):
        fresh = []
        for u in front:
            a, b = xy[u]
            sign = 1 - 2 * (u % 2)
            for i, v in enumerate(near[u]):
                if v not in near:
                    return {}
                k = (rotation[u] + i) % 3
                dx, dy = DIRECTIONS[k]
                point = a + sign * dx, b + sign * dy
                turn = (k - near[v].index(u)) % 3
                if v not in xy:
                    xy[v], rotation[v] = point, turn
                    fresh.append(v)
                elif xy[v] != point or rotation[v] != turn:
                    return {}
        front = fresh
    return xy if len(xy) == len(set(xy.values())) == 19 else {}


def weight(a, b):
    # z = a + b w with 1 + w + w^2 = 0. Keep z and z^2 exactly.
    # The last component is the coefficient of w in z^3 divided by six.
    return (1, a, b, a * a - b * b, 2 * a * b - b * b, a * b * (a - b) // 2)


def minus(a, b):
    return tuple(x - y for x, y in zip(a, b, strict=True))


def total(rows):
    a = b = c = d = e = f = 0
    for m, n, p, q, r, s in rows:
        a += m
        b += n
        c += p
        d += q
        e += r
        f += s
    return a, b, c, d, e, f


def unpack(key, point):
    """Traces of z* S and (z*)² Q, scaled to keep the arithmetic integral."""
    n, a, b, c, d, h = key
    _, x, y, p, q, sign = weight(*point)
    assert sign in (-1, 1)
    first = (2 * x - y) * a + (2 * y - x) * b
    second = (2 * p - q) * c + (2 * q - p) * d
    value, residue = divmod(3 * first + second, 9)
    assert residue == 0
    # The six-point Fourier inverse returns 6 times the requested
    # ring reading plus the reading at the centre.
    outside, centre = divmod(n + value + sign * h, 6)
    assert 0 <= outside <= 3 and centre <= 3
    return outside, centre


def complete(key, by_point):
    centre = None
    sites = []
    for z, u in by_point.items():
        if z == (0, 0):
            continue
        d, inferred = unpack(key, z)
        assert centre is None or inferred == centre
        centre = inferred
        sites.extend([u] * d)
    sites.extend([by_point[0, 0]] * centre)
    assert len(sites) == key[0]
    return tuple(sorted(sites))


@cache
def table(points):
    exact, linear, triples = {}, Counter(), Counter()
    for k in range(4):
        for sites in combinations_with_replacement(points, k):
            key = total(weight(*z) for z in sites)[:5]
            if k == 3:
                triples[key] += 1
            else:
                assert key not in exact
                exact[key] = sites
                linear[key[:3]] += 1
    return exact, linear, triples


class Book(NamedTuple):
    first: int
    last: int
    issues: int
    balance: int  # issues less receipts
    net: tuple    # receipts less issues on each side


class Panel:
    def __init__(self, near, xy):
        self.by_point = {z: u for u, z in xy.items() if u % 2 == 0}
        self.sites = tuple(self.by_point.values())
        self.exact, self.linear, self.triples = table(tuple(sorted(self.by_point)))
        weights = {u: weight(*z) for u, z in xy.items()}
        self.targets = []
        self.others = []
        for u, w in weights.items():
            sides = tuple(i for i, v in enumerate(near[u]) if v in self.sites)
            include = sides if u % 2 else range(3)
            diffs = [minus(w, weights[v]) if i in include else (0,) * 6
                     for i, v in enumerate(near[u])]
            loop = total(diffs)
            # A complete turn cancels at every interior station.
            if len(include) == 3:
                assert loop == (0,) * 6
            entries = {(i, j): total(diffs[(i + k) % 3] for k in range((j - i + 1) % 3))
                       for i in range(3) for j in range(3)}
            if u % 2:
                self.others.append((u, sides, w, entries, loop))
            else:
                self.targets.append((u, entries))

    def observe(self, directions, odd):
        """The target interface has just two doors per station. No counts."""
        rows = [entries[directions[u]] for u, entries in self.targets]
        for u, sides, w, entries, loop in self.others:
            book = odd[u]
            value = 0
            for k in sides:
                value += book.net[k]
            count = book.issues // 3 if len(sides) < 3 else 0
            rows.append(entries[book.first, book.last])
            if value or count:
                rows.append((value, value * w[1] + count * loop[1],
                             value * w[2] + count * loop[2],
                             value * w[3] + count * loop[3],
                             value * w[4] + count * loop[4],
                             value * w[5] + count * loop[5]))
        return total(rows)

    def decode(self, key):
        if key[0] > 2:
            return None
        return tuple(sorted(self.by_point[z] for z in self.exact[key]))


def snapshots(near, pages):
    """Read the recorded cuts, retaining the actual new intake separately."""
    at = {}
    state = {}
    for u, (row, changes) in pages.items():
        w = bytes.fromhex(row)
        n = len(w) - sum(map(int, changes))
        priority = [near[u].index(v) for v in sorted(near[u]) if v >= 0]
        at[u] = w, n, priority, changes
        state[u] = Book(-1, -1, 0, 0, (0, 0, 0))
    for t in range(sample["FIRST"], sample["LAST"] + 1):
        fresh = {}
        # On retained contacts compare each directed ticket with its
        # counterpart in order, including all five transmitted labels.
        issued, received = defaultdict(bytearray), defaultdict(bytearray)
        for u, (w, n, priority, changes) in at.items():
            start = 0 if t == sample["FIRST"] else n
            if start:
                n += int(changes[t - sample["FIRST"] - 1])
                at[u] = w, n, priority, changes
            first, last, paid, balance, values = state[u]
            values = list(values)
            for word in w[start:n]:
                k = word & 7
                if k < 3:
                    v = near[u][k]
                    if v in pages:
                        issued[u, v].append(word >> 3)
                    if first < 0:
                        first = k
                    assert last < 0 or k == (last + 1) % 3
                    paid += 1
                    balance += 1
                    values[k] -= 1
                    last = k
                else:
                    v = near[u][priority[k - 3]]
                    if v in pages:
                        received[v, u].append(word >> 3)
                    balance -= 1
                    values[priority[k - 3]] += 1
            assert first >= 0 and balance <= 3
            state[u] = Book(first, last, paid, balance, tuple(values))
            if start:
                if u % 2 == t % 2:
                    slots = tuple((v & 7) - 3 for v in w[start:n])
                    assert all(k >= 0 for k in slots) and slots == tuple(sorted(set(slots)))
                    fresh[u] = tuple(near[u][priority[k]] for k in slots)
                else:
                    assert all(v & 7 < 3 for v in w[start:n])
                    fresh[u] = tuple(near[u][v & 7] for v in w[start:n])
        assert issued == received
        yield t, state.copy(), fresh


def recordings():
    raw = json.loads(gzip.decompress(sample["FILE"].read_bytes()))
    tests = [(level, seed) for level in (2, 202) for seed in sample["SEEDS"]]
    for expected, (level, seed, _, rows) in zip(tests, raw, strict=True):
        assert (level, seed) == expected
        pages = {int(u): row for u, row in rows.items()}
        near = {u: neighbours(level, u) for u in pages}
        yield level, seed, near, list(snapshots(near, pages))


def check(panels, state, counts):
    odd = {u: row for u, row in state.items() if u % 2}
    directions = {u: (row.first, row.last) for u, row in state.items() if not u % 2}
    launches = set()
    for panel in panels:
        key = panel.observe(directions, odd)
        forecast = panel.decode(key[:5])
        full = complete(key, panel.by_point)
        # Open the withheld counts only to score. They never select a panel.
        truth = []
        for u in panel.sites:
            d = state[u].balance
            assert 0 <= d <= 3
            truth.extend([u] * d)
        assert full == tuple(sorted(truth))
        counts["full"] += 1
        counts["units"] += len(full)
        counts["panels"] += 1
        if forecast is None:
            counts["over"] += 1
            if key[0] == 3:
                counts["three"] += 1
                counts["triple_tie"] += int(panel.triples[key[:5]] > 1)
            continue
        assert forecast == tuple(sorted(truth))
        counts["decoded"] += 1
        if len(forecast) == 2:
            counts["pairs"] += 1
            counts["first_tie"] += int(panel.linear[key[:3]] > 1)
            if forecast[0] == forecast[1]:
                counts["same"] += 1
                launches.add(forecast[0])
    return launches
