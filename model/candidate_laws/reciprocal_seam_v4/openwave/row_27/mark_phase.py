"""Two-port field echoes at the 34 marks. A blind triangular-plate check."""

from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from . import turned_clock as clock

OUT = Path(__file__).with_suffix(".json")
CONTROL = (1597149480, 1597149690)
STEPS = {(1, 0), (0, 1), (1, -1), (-1, 0), (0, -1), (-1, 1)}


def echoes(pairs):
    """Unit impulse at slots 0 and 1 separately. The mirror feeds back both."""
    ports, areas = clock.h.field.chart()
    names, _, parity = clock.h.screen_patch.read()
    rows = {
        (int(n), k): r
        for n in names[parity == 0]
        for k, r in enumerate(ports.get(n, ()))
        if r
    }
    index = {p: i for i, p in enumerate(rows)}
    i, j, v = zip(
        *[(index[p], f, sign) for p, row in rows.items() for f, sign in row.items()],
        strict=True,
    )
    c = csr_matrix((v, (i, j)), shape=(len(rows), len(areas)), dtype=float)
    a = np.array(areas)
    boundary = c[:, a < 0].getnnz(axis=1) > 0
    c = c[:, a > 0]
    home, mirror = [
        np.array([[index[n, 0], index[n, 1]] for n in col])
        for col in zip(*pairs, strict=True)
    ]
    assert not (boundary[home].any() or boundary[mirror].any())
    probes = c[home.ravel()].T.tocsr()
    columns = np.arange(len(pairs) * 2)
    tx = columns.repeat(2)
    rx = np.repeat(mirror, 2, axis=0).ravel()
    src = np.repeat(home, 2, axis=0).ravel()

    # One sparse column per differential launch. Match each mirror only
    # to its own sender. A fixed mirror sign keeps the evolution linear.
    def trial(sign):
        flux = probes.copy()
        e = csr_matrix((len(rows), len(columns)))
        for _ in range(4):
            assert not e[boundary].nnz
            flux = flux - c.T @ e / 3
            e = e + c @ flux.multiply((1 / (3 * a[a > 0]))[:, None])
            yield np.asarray(e[src, tx]).reshape(-1, 2, 2)
            read = np.asarray(e[rx, tx])
            block = csr_matrix((read.ravel(), (tx, rx)), shape=e.T.shape)
            flux = flux + sign * c.T @ block.T

    plus, minus = [np.stack(list(trial(s))) for s in (1, -1)]
    return (plus - minus) / 2


def phase(samples):
    """Fourth and sixth coefficients in the determinant of the home response."""

    def cross(x, y):
        return x[:, 0, 0] * y[:, 1, 1] - x[:, 0, 1] * y[:, 1, 0]

    zero, a, b, c = samples
    assert not np.any(zero)
    return np.stack([cross(a, a), cross(b, b) + cross(a, c) + cross(c, a)], axis=1)


def squared(x, y):
    a, b = x[0] - y[0], x[1] - y[1]
    return a * a + b * b + a * b


def layouts(group, adj, induced=True):
    """Enumerate unit meshes up to translation and dihedral symmetry."""
    u, v, w = next(
        (i, j, k)
        for i, j, k in combinations(sorted(group), 3)
        if j in adj[i] and k in adj[i] & adj[j]
    )

    def extend(pos):
        if len(pos) == len(group):
            yield pos
            return
        options = []
        used = set(pos.values())
        for i in sorted(group - pos.keys()):
            linked = adj[i] & pos.keys()
            if not linked:
                continue
            x, y = pos[min(linked)]
            trial = {(x + a, y + b) for a, b in STEPS} - used
            for j, p in pos.items():
                if induced or j in linked:
                    trial = {z for z in trial if (squared(z, p) == 1) == (j in linked)}
            options.append((len(trial), i, trial))
        _, i, placed = min(options)
        for value in sorted(placed):
            yield from extend({**pos, i: value})

    yield from extend({u: (0, 0), v: (1, 0), w: (0, 1)})


def decode(pairs, keep):
    adj = {n: set() for pair in pairs for n in pair}
    for (i, j), yes in zip(pairs, keep, strict=True):
        if yes:
            adj[i].add(j)
            adj[j].add(i)
    pos = {}
    counts = []
    component = {}
    while len(pos) < len(adj):
        group = {min(adj.keys() - pos.keys())}
        while new := set.union(*(adj[n] for n in group)) - group:
            group |= new
        (unique,) = layouts(group, adj)
        counts.append([len(group), len(list(layouts(group, adj, False)))])
        component.update(dict.fromkeys(group, len(counts)))
        pos.update(unique)
    return pos, counts, component


def report():
    data = clock.h.screen_inputs.read()
    labels = [data["pairs"][data["ids"].index(h)] for row in clock.PANELS for h in row]
    names = sorted(set(np.ravel(labels).tolist()))
    pairs = list(combinations(names, 2))
    samples = echoes(pairs + [CONTROL])
    assert abs(samples).max() < 2
    score = abs(phase(samples))
    threshold = 3e-6
    choice = score.max(axis=1) > threshold
    assert score.max(axis=1)[choice].min() > 6e-6
    assert score.max(axis=1)[~choice].max() < 1e-13
    pos, counts, component = decode(pairs, choice[:-1])
    assert all({component[i], component[j]} == {1, 2} for i, j in labels)
    aligned = np.array([sorted(p, key=component.get) for p in labels]).reshape(5, 8, 2)
    spans = [
        [
            sum(
                squared(pos[x], pos[y]) for x, y in zip(group[i], group[j], strict=True)
            )
            for i, j in combinations(range(8), 2)
        ]
        for group in aligned
    ]
    assert all(row == spans[0] for row in spans) and all(x % 2 == 0 for x in spans[0])
    # Only here use the signed routes to check all in-sheet distances.
    routes = {n: np.asarray(r) for n, *r in data["routes"]}

    def held(i, j):
        v = routes[i] - routes[j]
        return int(v @ v) // 2

    assert all(
        squared(pos[x], pos[y]) == held(x, y)
        for x, y in pairs
        if component[x] == component[y]
    )
    assert choice[-1]
    return dict(
        manifest=data["manifest_sha256"],
        patch=clock.h.screen_patch.PIN,
        extract=clock.h.screen_inputs.EXTRACT,
        arms=len(pairs),
        component_size_and_relaxed_count=counts,
        layouts=[[n, component[n], *pos[n]] for n in names],
        orders="".join(
            "4" if a > threshold else "6" if b > threshold else "."
            for a, b in score[:-1]
        ),
        range_squares=[i // 2 for i in spans[0]],
        control=dict(
            names=CONTROL, actual_square=held(*CONTROL), pass_detector=bool(choice[-1])
        ),
        scope="Conditional triangular calibration on these 34 marks. Orders in lexicographic pair order.",
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
