"""Audit recorded ranks from arrivals, without a scheduler or an embedding."""

import json
from functools import reduce

from .. import law
from ..fields.readings import decode
from .causal_reader import HERE, rank


def events(seals, arrivals):
    """Read inclusive predecessors by journal contents, independently of dependency closure."""
    graph = decode(seals)
    n = len(seals)
    versions = len(arrivals[0]) + 3
    past = [0] * (n * versions)
    signs = [0] * len(past)
    for h, (own, _) in enumerate(seals):
        for k, (x, _, y, w) in enumerate(own):
            assert w == x * y
            a = h * versions + k
            signs[a] = (x < 0) * 2 + (y < 0)
            past[a] = ((2 << k) - 1) << (h * versions)
        for radius, batches in enumerate(arrivals[h]):
            a = h * versions + 3 + radius
            for earlier, batch in enumerate(arrivals[h][: radius + 1]):
                for i in batch:
                    # Each seal and its already completed growth steps.
                    past[a] |= ((1 << (4 + radius - earlier)) - 1) << (i * versions)
                    for origin, prefix in zip(graph[i], seals[i][1], strict=True):
                        assert seals[origin][0][: len(prefix)] == prefix
                        past[a] |= ((1 << len(prefix)) - 1) << (origin * versions)
            assert past[a] >> a & 1
    return versions, signs, past


def histograms(values, past):
    """Work in the exact-type basis. Every nonzero input gets one indicator."""
    occurrences = {}
    for i, x in enumerate(values):
        if x:
            occurrences[x] = occurrences.get(x, 0) | (1 << i)
    masks = list(occurrences.values())
    return [
        sum(((p & m).bit_count() & 1) << j for j, m in enumerate(masks)) for p in past
    ]


def check(case, record):
    assert record["digest"] == case["digest"]
    h = case["receiver"]
    T, w, past = events(record["seals"], record["arrivals"])
    end = (h + 1) * T - 1
    finals = past[T - 1 :: T]
    common = reduce(int.__and__, finals)
    # Each lift in this basis differs by an invertible change of coordinates.
    # The following lift sees a permutation of the distinct nonzero types.
    rows = [w]
    for _ in range(3):
        rows.append(histograms(rows[-1], past))
    for name, selector in [
        ("ticks", ((1 << T) - 1) << (h * T)),
        ("past", past[end]),
        ("common", common),
        ("full", (1 << len(w)) - 1),
    ]:
        ids = [i for i in range(len(w)) if selector >> i & 1]
        scope = case["scopes"][name]
        assert len(ids) == scope["events"]
        for k, r in enumerate(rows):
            v = [r[i] for i in ids]
            assert rank(v) == scope["ranks"][k]
            assert len(set(v) - {0}) == scope["nonzero_types"][k]
        if name != "ticks":
            assert scope["ranks"][4] == len({rows[3][i] for i in ids} - {0})
    assert all(case["controls"]["erase_order"][k] <= 3 for k in (1, 2, 3, 4))
    assert case["scopes"]["ticks"]["ranks"][2] == rank(case["receiver_words"][2])


def main():
    if not __debug__:
        raise RuntimeError("Assertions required")
    runs = json.loads((HERE / "results.json").read_text())["runs"]
    archive = {
        (r["n"], r["seed"]): r
        for r in json.loads((law.RECORDS / "books.json").read_text())["runs"]
    }
    for case in runs:
        n, s = case["n"], case["seed"]
        if "failure" in case:
            print(n, s, case["failure"])
            continue
        record = (
            archive[n, s]
            if case["archive"]
            else json.loads((HERE / "books" / f"{n}-{s}.json").read_text())
        )
        check(case, record)
        print(n, s, "verified")


if __name__ == "__main__":
    main()
