"""Check the 127-coordinate result on a single causal past from actual local deliveries."""

import json

from .. import law, network
from ..fields import readings
from .causal_reader import HERE, lift, ones, rank
from .verify import events, histograms


def compare():
    # Use a different legal schedule from the ten-book series.
    pages, books, _, clocks = law.run(1, law.opening(80, 321), order=1)
    digest = network.digest(pages, books)
    assert digest == next(
        case["digest"]
        for case in json.loads((law.RECORDS / "books.json").read_text())["runs"]
        if case["n"] == 80 and case["seed"] == 321
    )
    T = clocks[8][-1]
    assert T == 15
    seals = [books[8][-1][i] for i in range(80)]
    # Infer which reports could be known from this one book, then check them.
    distances = readings.distance(readings.decode(seals))
    arrivals = [
        [[i for i in range(80) if d[i] == r] for r in range(T - 3)] for d in distances
    ]
    for h, batches in enumerate(arrivals):
        for r, group in enumerate(batches):
            prior = books[h][r - 1] if r else {}
            assert set(group) == set(books[h][r]) - set(prior)
            assert all(books[h][r][i] == seals[i] for i in group)
    _, w, masks = events(seals, arrivals)
    y = histograms(histograms(w, masks), masks)
    full = [
        h
        for h, m in enumerate(masks[T - 1 :: T])
        if len({y[a] for a in ones(m)} - {0}) == 127
    ]
    assert 8 in full and 79 not in full
    cases = []
    for h in (8, 79):
        # Restrict first, then compute. No events outside this ancestor set enter the reader.
        ids = list(ones(masks[(h + 1) * T - 1]))
        where = {a: i for i, a in enumerate(ids)}
        past = [tuple(where[b] for b in ones(masks[a])) for a in ids]
        rows = [w[i] for i in ids]
        for n in (2, 3):
            rows = lift(rows, past, n)
        missing = sorted(set(range(1, 128)) - set(rows))
        r = rank(lift(rows, past, 7))
        assert r == 127 - len(missing) == len({y[a] for a in ids} - {0})
        cases.append(dict(home=h, events=len(ids), missing_R2=missing, rank_R3=r))
    return dict(
        seed=321,
        homes=80,
        order=1,
        digest=digest,
        version=T,
        complete_pasts=full,
        checks=cases,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    result = compare()
    print(result)
    (HERE / "pasts.json").write_text(json.dumps(result, indent=2) + "\n")
