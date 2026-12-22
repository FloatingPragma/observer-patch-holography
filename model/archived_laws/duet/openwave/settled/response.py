"""After repair, can a probe measure the potential using two prices?"""

from collections import Counter
from fractions import Fraction
from itertools import permutations
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.duet.openwave.writer import check, paths

RECEIPT = Path(__file__).with_suffix(".json")
DEN = 60


def field(path):
    gains = paths.field(path)
    return np.array([gains.get(e, 0) for e in paths.edges()], dtype=np.int64)


def inverse(D, d):
    # Invert from the independent pulse resistances, setting the diagonal to zero.
    z = np.array([0, 19, 27, 32, 34, 35], dtype=np.int64)
    g = -z[d]
    assert np.array_equal(D @ D.T @ g, DEN * np.eye(20, dtype=int) - 3)
    return g


def short_routes(x, y, current):
    # Integer copies of positive current on the contact orientation.
    remaining = {}
    for (i, j), value in zip(paths.edges(), current, strict=True):
        if value:
            remaining[(j, i) if value > 0 else (i, j)] = abs(int(value))
    out = []
    while remaining:
        path = [x]
        while path[-1] != y:
            i = path[-1]
            j = min(b for a, b in remaining if a == i)
            assert j not in path
            path.append(j)
        bonds = list(zip(path, path[1:]))
        count = min(remaining[e] for e in bonds)
        for e in bonds:
            remaining[e] -= count
            if remaining[e] == 0:
                del remaining[e]
        out.append((path, count))
    assert sum(k for _, k in out) == DEN
    assert np.array_equal(sum(k * field(p) for p, k in out), current)
    return out


def locality(x, y, D, d, g):
    # A direct writer fixes every disjoint edge. Prove uniqueness of the
    # remaining traversals by deleting leaves of the unknown graph.
    current = D.T @ (g[:, y] - g[:, x])
    pending = [e for e in paths.edges() if x in e or y in e]
    while pending:
        degree = Counter(i for e in pending for i in e)
        leaf = next(i for i, k in degree.items() if k == 1)
        pending.remove(next(e for e in pending if leaf in e))
    routes = short_routes(x, y, current)
    forced = [e for e, k in zip(paths.edges(), current, strict=True) if k]
    radius = max(min(d[x, h], d[y, h]) for edge in forced for h in edge)
    return dict(
        contacts=len(forced),
        mean_length=str(Fraction(int(sum(abs(current))), DEN)),
        radius=int(radius),
    ), routes


def mass(x, y, e, avoid):
    bins = Counter()
    off = n_contact = 0
    minimum = None
    mean_steps = 0
    for p, n in paths.routes(x, y):
        probe = field(p)
        score = int(e @ probe)
        bins[score] += n
        mean_steps += n * (len(p) - 1)
        if not set(p).intersection(avoid):
            if len(avoid) == 2:
                assert score == 0
            off += n
        if np.any(e * probe):
            n_contact += n
        if score != 0:
            minimum = min(len(p) - 1, minimum or 20)
    assert sum(bins.values()) == paths.TREES
    mean = Fraction(sum(k * v for k, v in bins.items()), paths.TREES)
    return dict(
        counts={str(k): v for k, v in sorted(bins.items())},
        mean=str(mean),
        off_poles=str(Fraction(off, paths.TREES)),
        contact=str(Fraction(n_contact, paths.TREES)),
        first_nonzero=minimum,
        mean_steps=str(Fraction(mean_steps, paths.TREES)),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Use assertions")
    D, C, d = check.layout()
    g = inverse(D, d)
    assert (D @ C == 0).all()
    reach = {}
    lengths = Counter()
    scores = Counter()
    # Reach all ordered disjoint choices using a writer avoiding the waiting pair.
    for x, y in permutations(range(20), 2):
        limits, short = locality(x, y, D, d, g)
        assert reach.setdefault(str(d[x, y]), limits) == limits
        if (x, y) == (8, 18):
            minimal = short
        others = [i for i in range(20) if i not in (x, y)]
        h = np.where(abs(D) @ abs(D.T), 1, 20)
        np.fill_diagonal(h, 0)
        h[[x, y], :] = 20
        h[:, [x, y]] = 20
        for k in others:
            h = np.minimum(h, h[:, [k]] + h[[k], :])
        potential = g[:, y] - g[:, x]
        # Uncensored first-hit weights from the neutral pulse.
        current = np.zeros(30, dtype=np.int64)
        for path, n in paths.routes(x, y):
            current += n * field(path)
        assert np.array_equal(current * DEN, paths.TREES * (D.T @ potential))
        for u, v in permutations(others, 2):
            lengths[int(h[u, v])] += 1
            scores[int(potential[v] - potential[u])] += 1
    assert max(lengths) == 6 and sum(lengths.values()) == 116280
    # Changing the circulation while preserving the endpoint response.
    old = field((2, 3, 4, 0))
    e = old - int(np.sign(C[:, 0] @ old)) * C[:, 0]
    assert np.array_equal(e, field((2, 1, 0))) and max(abs(C.T @ e)) <= 2
    direct = field((6, 15))
    assert max(abs(C.T @ direct)) <= 2
    first = mass(8, 18, e, (2, 0))
    before = mass(8, 18, old, (2, 3, 4, 0))
    second = mass(8, 18, direct, (6, 15))
    assert first["mean"] == before["mean"] == "-1/30" and second["mean"] == "1/30"
    assert before["counts"] != first["counts"]
    assert (first["first_nonzero"], second["first_nonzero"]) == (7, 9)
    return dict(
        settings=sum(scores.values()),
        nonzero=sum(scores.values()) - scores[0],
        distinct=len(scores),
        maximum=str(Fraction(max(scores), DEN)),
        writer_lengths={str(k): v for k, v in sorted(lengths.items())},
        bounds=reach,
        minimum_8_to_18=[dict(path=p, count=n) for p, n in minimal],
        before=before,
        settled=first,
        far=second,
    )


def verify():
    data = collect()
    if data != json.loads(RECEIPT.read_text()):
        raise ValueError("Settled response changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
