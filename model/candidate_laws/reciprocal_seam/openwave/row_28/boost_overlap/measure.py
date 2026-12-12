"""Joint modular responses to the same compact displacement on intersecting regions."""

from fractions import Fraction as Q
import json

import networkx as nx
import numpy as np

from .acquire import HERE, preparation, verify, p
from .routes import cycle, launches
from ...experiments.loop_caps import charge as ch

GRID = 10**11


def regions(s, labels):
    spokes = p.neighbours(s, 0)
    sources = [0, *spokes]
    groups = [
        set(nx.single_source_shortest_path_length(s.dual, f, cutoff=3)) for f in sources
    ]
    groups.extend([groups[0] | g for g in groups[1:6]])
    groups.extend([groups[0] & g for g in groups[1:6]])
    p.require(len(set(map(frozenset, groups))) == 16, "Duplicate reader")
    for region in groups:
        p.require(
            region.issubset(labels) and all({f, *s.dual[f]} <= region for f in sources),
            "Failed containment",
        )
    return sources, [[i for i, x in enumerate(labels) if x in g] for g in groups]


def limits(pair):
    lo, hi = pair
    return [int(lo * GRID // 1), int(-(-hi * GRID // 1))]


def read(X, P, labels, sources, pairs):
    region = ch.propose(X, P)
    w, _, lam = region
    floor, e = ch.certify(X, P, region)
    low, high = zip(*(ch.integral(j) for j in lam), strict=True)

    def response(vector):
        y = [Q(int(u) ** 2, 4 * ch.UNIT**2) for u in vector]
        return (
            sum(t * b for t, b in zip(y, low, strict=True)) / (1 + e),
            sum(t * b for t, b in zip(y, high, strict=True)) / (1 - e),
        )

    base = [w[labels.index(f)] for f in sources]
    singles = [response(b) for b in base]
    same = [response(base[i] + base[j]) for i, j in pairs]
    opposite = [response(base[i] - base[j]) for i, j in pairs]
    # The quadratic response of a fourth program follows without any lapse model.
    for (i, j), together, against in zip(pairs, same, opposite, strict=True):
        target = (
            2 * (singles[i][0] + singles[j][0]) - together[1],
            2 * (singles[i][1] + singles[j][1]) - together[0],
        )
        p.require(target[0] <= against[1] and against[0] <= target[1], "Parallelogram")
    return dict(
        faces=labels,
        floor=float(f"{float(floor):.6g}"),
        relative_width=float(f"{float(e):.6g}"),
        reading=[limits(r) for r in singles + same],
        opposite=[limits(r) for r in opposite],
    )


def records():
    s, ref = preparation()
    X, P = [
        np.array(a, dtype=object)
        for a in verify(json.loads((HERE / "returns.json").read_text()))
    ]
    labels = ref["labels"]
    sources, groups = regions(s, labels)
    pairs = [(0, i) for i in range(1, 6)] + [(i, 1 + i % 5) for i in range(1, 6)]
    terms = [(i,) for i in range(6)] + pairs
    roster = launches(s, sources, terms)
    rot = cycle(s, labels, sources)
    ix = [labels.index(rot[v]) for v in labels]
    for matrix in (X, P):
        p.require(
            np.array_equal(matrix, matrix[np.ix_(ix, ix)]), "Circuit rotations disagree"
        )
    cols = [
        terms.index(tuple(sources.index(rot[sources[i]]) for i in term))
        for term in terms
    ]
    result = []
    for t, group in enumerate(groups):
        if t in (0, 1, 6, 11):
            idx = np.ix_(group, group)
            entry = read(X[idx], P[idx], [labels[i] for i in group], sources, pairs)
        else:
            previous = result[-1]
            faces = [labels[i] for i in group]
            p.require(
                set(map(rot.get, previous["faces"])) == set(faces),
                "Bad rotation of region",
            )
            entry = dict(
                previous,
                faces=faces,
                reading=[previous["reading"][cols.index(j)] for j in range(16)],
                opposite=[
                    previous["opposite"][cols.index(j) - 6] for j in range(6, 16)
                ],
            )
        result.append(entry)
    return dict(
        **{
            k: ref[k]
            for k in (
                "release",
                "manifest_sha256",
                "archive_sha256",
                "seed",
                "digest",
                "steps",
                "cap_entry_error",
            )
        },
        sources=sources,
        routes=roster,
        rows=result,
        grid=GRID,
    )


if __name__ == "__main__":
    print(json.dumps(records(), indent=2))
