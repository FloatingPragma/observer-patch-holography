"""What the equality pattern alone predicts about previously unread ranges."""

from collections import Counter
from itertools import combinations, permutations, product
import json
from random import Random

from flint import fmpz_mat
import numpy as np

from ..screen import Screen
from .field import unfold
from .front import prepare
from .ranging import read
from .rings import SITES, HOMES, panel_matrix, geometry
from .survey import SEED
from .survey_panel import links, measured, samples


def cycles(table, group, edge):
    """Trace each six-cycle, checking both neighbours at every vertex."""
    adj = {i: {j for j in group if table[i][j] == edge} for i in group}
    if any(len(g) != 2 for g in adj.values()):
        raise ValueError("Missing or repeated incidence")
    left = set(group)
    while left:
        start = min(left)
        ring = [start, min(adj[start])]
        while len(ring) < 6:
            (j,) = adj[ring[-1]] - {ring[-2]}
            if j in ring:
                raise ValueError("Short cycle")
            ring.append(j)
        if start not in adj[ring[-1]]:
            raise ValueError("Cycle did not close")
        left.difference_update(ring)
        yield ring


def orders(ring):
    for seq in (ring, ring[::-1]):
        for i in range(6):
            yield seq[i:] + seq[:i]


def reconstruct(table):
    """Return all squared ranges in the caller's order. Give equal labels equal ranges."""
    if len(table) != 19 or any(len(row) != 19 for row in table):
        raise ValueError("Need nineteen reports")
    if any(table[i][i] is not None for i in range(19)):
        raise ValueError("A self report entered the range test")
    if any(table[i][j] != table[j][i] for i, j in combinations(range(19), 2)):
        raise ValueError("Nonreciprocal reports")
    (centre,) = [i for i, row in enumerate(table) if row.count(None) == 1]
    near = sorted((n, k) for k, n in Counter(table[centre]).items() if k is not None)
    if [n for n, _ in near] != [6, 12]:
        raise ValueError("Missing radial classes")
    small, large = near[0][1], near[1][1]

    def group(tag):
        return [i for i, k in enumerate(table[centre]) if k == tag]

    (a,) = cycles(table, group(small), small)
    b, c = cycles(table, group(large), large)
    solutions = []
    # Fix the arbitrary rotation and reflection of the six-member orbit.
    for left, right in permutations((b, c)):
        for f, g in product(orders(left), orders(right)):
            ids = [centre] + a + f + g
            try:
                _, points = geometry([[table[i][j] for j in ids] for i in ids])
            except ValueError:
                continue
            x, y = np.array(points, dtype=int)[np.argsort(ids)].T
            solutions.append(
                (3 * np.subtract.outer(x, x) ** 2 + np.subtract.outer(y, y) ** 2) // 4
            )
    if not solutions or not all(np.array_equal(z, solutions[0]) for z in solutions):
        raise ValueError("No unique range reconstruction")
    return solutions[0], len(solutions)


def responses():
    """Raw paired-time Chebyshev polynomials projected onto the doubled sites."""
    polynomials = [[1], [3, 2]]
    for _ in range(2, 15):
        p = [0] * (len(polynomials[-1]) + 1)
        for j, c in enumerate(polynomials[-1]):
            p[j] += 6 * c
            p[j + 1] += 4 * c
        for j, c in enumerate(polynomials[-2]):
            p[j] -= 81 * c
        polynomials.append(p)
    # Spatial powers of B squared on a unit launch in the alternating frame.
    steps = ((1, 0), (0, 1), (1, -1), (-1, 0), (0, -1), (-1, 1))
    layers = [Counter({(0, 0): 1})]
    for _ in range(7):
        row = Counter()
        for (u, v), w in layers[-1].items():
            row[u, v] += 6 * w
            for x, y in steps:
                row[u + x, v + y] -= w
        layers.append(row)
    result = {}
    for n in range(7):
        for a in range(n // 2 + 1):
            b = n - a
            r = n * n - a * b
            assert r not in result
            x = [
                3 * sum(k * layers[j][a, b] for j, k in enumerate(p[::2]))
                for p in polynomials[1:]
            ]
            result[r] = tuple(
                x[i] - 12 * x[i - 1] + 70 * x[i - 2] - 972 * x[i - 3] + 6561 * x[i - 4]
                for i in range(4, 14)
            )
    return result


def collision(d):
    """Every binary difference has entries -1, 0, 1. Only enumerate free entries."""
    rows, den, rank = fmpz_mat(d.T.tolist()).rref()
    rows = [list(map(int, r)) for r in rows.tolist()[:rank]]
    pivot = [next(j for j, v in enumerate(r) if v) for r in rows]
    free = sorted(set(range(len(d))) - set(pivot))
    for signs in product((-1, 0, 1), repeat=len(free)):
        if not any(signs):
            continue
        x = [0] * len(d)
        for i, v in zip(free, signs):
            x[i] = v
        for i, r in zip(pivot, rows):
            v = -sum(r[k] * x[k] for k in free)
            if v not in (-den, 0, den):
                break
            x[i] = int(v // den)
        else:
            assert not (np.array(x, dtype=object) @ d).any()
            return x
    return None


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    s = Screen(5)
    patch = unfold(s, SITES[0], 40)
    tree = links(s, SITES)
    setup, _, _, digest = prepare(s, patch, SEED + 3)
    rng = Random(14130216)
    tags = list(range(100, 300))
    rng.shuffle(tags)
    labels = {}
    table = []
    rows = []
    for h in SITES:
        book, _ = measured(s, setup, [h], tree, digest)
        rows.append(np.stack([samples(book[:, j]) for j in HOMES]))
        row = []
        for j in SITES:
            v = None if j == h else read(book[1::2, j].sum(axis=1))
            row.append(
                None if v is None else labels.setdefault(v.ratios, tags[len(labels)])
            )
        table.append(row)
    order = list(range(19))
    rng.shuffle(order)
    fitted, registrations = reconstruct([[table[i][j] for j in order] for i in order])
    back = np.argsort(order)
    predicted = fitted[back][:, back]
    curves = responses()
    d = np.stack(rows, axis=1)
    pairs = {}
    for count in (7, 19):
        aliases = {}
        for i, j in combinations(range(6), 2):
            v = collision(panel_matrix(d, (i, j))[:count])
            if v is not None:
                aliases[f"{HOMES[i]}-{HOMES[j]}"] = v
        pairs[str(count)] = aliases
    setup, _, code, digest = prepare(s, patch, SEED + 5)
    scores = Counter()
    for i, h in enumerate(SITES):
        book, _ = measured(s, setup, [h], tree, digest)
        for j, k in enumerate(SITES):
            z = np.array(curves[predicted[i, j]], dtype=object)
            y = samples(book[:, k])
            kind = "self" if i == j else "missing" if table[i][j] is None else "seen"
            scores[kind] += 1
            scores[kind + "_right"] += int(
                np.array_equal(y, z) or np.array_equal(y, -z)
            )
            if i == j:
                continue
            local = book[(i + j) % 2 :, k].sum(axis=1)
            answers = [
                v for phase in (0, 1) if (v := read(local[phase::2])) is not None
            ]
            scores["ties"] += int(len(answers) > 1)
            scores["decline"] += int(not answers)
            scores["matched"] += int(
                len(answers) == 1 and answers[0].squared == predicted[i, j]
            )
    return dict(
        registrations=registrations,
        frame=code,
        replay=digest.hexdigest(),
        collisions=pairs,
        scores=dict(scores),
    )


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
