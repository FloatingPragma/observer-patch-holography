"""Separate simultaneous tree-side launches from a single home on Hinge."""

from collections import Counter
from itertools import product
import json

from flint import fmpz_mat
import numpy as np

from .. import law
from ..run import targets
from ..screen import Screen
from .field import unfold
from .front import prepare
from .propagation import launches, release, toggle
from .survey import SOURCES, STATIONS, SEED, STOP

LISTEN = STATIONS[7:] + SOURCES[:1]
SETTINGS = tuple(product(range(2), repeat=len(SOURCES)))


def links(s, stations=STATIONS):
    parent, _ = law.tree(s)
    child = np.flatnonzero(parent >= 0)
    h, k = s.slot(child, parent[child])
    result = {}
    for i, j in zip(h, s.across[h, k], strict=True):
        if i in stations:
            result.setdefault(int(i), []).append(int(j))
        if j in stations:
            result.setdefault(int(j), []).append(int(i))
    return {i: tuple(sorted(result[i])) for i in stations}


def samples(words):
    x = words[1::2].sum(axis=-1)
    return x[4:] - 12 * x[3:-1] + 70 * x[2:-2] - 972 * x[1:-3] + 6561 * x[:-4]


def measured(s, opening, selected, tree, digest, stop=STOP):
    op = opening
    ends = set()
    for i in selected:
        (j,) = tree[i]
        (k,) = np.flatnonzero(s.across[i] == j)
        op = toggle(s, op, i, int(k))
        ends.update((i, j))
    assert len(ends) == 2 * len(selected)
    book = release(s, op, targets(s, "hinge"), False, stop, digest)
    # Independent integer replay of every arrival, with no supplied counts.
    signs, _, counts = law.settle(s, op)
    x = law.start(s, counts.astype(object))
    for row in book:
        x = law.step(s, signs, x)
        assert np.array_equal(x, row)
    observed = launches(s, book)
    assert np.array_equal(observed, counts)
    assert set(np.flatnonzero(observed != 3)) == ends
    return book, observed


def observe(s, opening, selected, tree, digest):
    book, observed = measured(s, opening, selected, tree, digest)
    return np.stack([samples(book[:, h]) for h in LISTEN]), tuple(
        int(observed[i]) - 3 for i in SOURCES
    )


def rank(a):
    return fmpz_mat(a.tolist()).rank()


def right_inverse(d):
    # Row reduction on [D I] supplies B on the pivot columns. Keep one
    # positive integer denominator common to all entries of B.
    n, width = d.shape
    joined = np.hstack([d, np.eye(n, dtype=object)])
    rows, den, _ = fmpz_mat(joined.tolist()).rref()
    b = np.zeros((width, n), dtype=object)
    for row in rows.tolist():
        pivot = next(i for i, v in enumerate(row) if v)
        if pivot >= width:
            return None
        b[pivot] = list(map(int, row[width:]))
    assert np.array_equal(d @ b, int(den) * np.eye(n, dtype=object))
    return b, int(den)


def distinguish(d):
    codes = np.array(SETTINGS, dtype=object) @ d
    return dict(
        prefix=[rank(d[:, :i]) for i in range(1, 11)],
        subsets=[len({tuple(z) for z in codes[:, :i]}) for i in range(1, 11)],
        lost_rank=[rank(np.delete(d, i, axis=1)) for i in range(10)],
        lost_subsets=[
            len({tuple(z) for z in np.delete(codes, i, axis=1)}) for i in range(10)
        ],
        hamming=min(
            int(np.count_nonzero(codes[i + 1 :] != x, axis=1).min())
            for i, x in enumerate(codes[:-1])
        ),
    )


def compare(d, inverses, readings, truth, counts):
    for i, solver in enumerate(inverses):
        if solver is None:
            continue
        b, den = solver
        w = readings[i] @ b
        fit = np.array_equal(w @ d[i], den * readings[i])
        counts["fits"] += int(fit)
        if fit:
            counts["binary"] += int(all(v in (0, den) for v in w))
            counts["right"] += int(tuple(w) == tuple(den * v for v in truth))
            counts["forecast"] += sum(
                int(np.array_equal(w @ other, den * readings[j]))
                for j, other in enumerate(d)
                if i != j
            )


def collect():
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    s = Screen(5)
    patch = unfold(s, SOURCES[0], 40)
    tree = links(s)
    op, _, _, digest = prepare(s, patch, SEED)
    d = np.stack([observe(s, op, [h], tree, digest)[0] for h in SOURCES], axis=1)
    solvers = [right_inverse(x) for x in d]
    info = [distinguish(x) for x in d]
    calibration = digest.hexdigest()
    op, _, code, digest = prepare(s, patch, SEED + 2)
    result = {}
    for name, releases in (
        ("subsets", [[h for h, a in zip(SOURCES, m) if a] for m in SETTINGS]),
        ("outside", [[h] for h in LISTEN[:-1]]),
    ):
        counts = Counter()
        for selected in releases:
            y, check = observe(s, op, selected, tree, digest)
            compare(d, solvers, y, check, counts)
            assert check == tuple(int(h in selected) for h in SOURCES)
        result[name] = dict(counts)
    return dict(
        stations=list(LISTEN),
        frame=code,
        calibration=calibration,
        replay=digest.hexdigest(),
        readers=info,
        **result
    )


if __name__ == "__main__":
    print(json.dumps(collect(), indent=2))
