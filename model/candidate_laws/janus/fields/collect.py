"""Replay v1. Keep a receiver's seals and the observed per-receiver deliveries."""

import json
from hashlib import sha256

from ..law import opening, run, network as net, RECORDS as HERE


def read(level, seed, archive):
    n = net.levels()[level][0].n_homes
    start = opening(n, seed)
    pages, books, _, clocks = run(level, start)
    for order in (1, 2):
        alt, logs, _, versions = run(level, start, order)
        assert (alt, logs, versions) == (pages, books, clocks)
    before = net.digest(pages, books)
    reference = next(
        (a for a in archive if a["homes"] == n and a["seed"] == seed), None
    )
    if reference:
        assert reference["digest"] == before
    final = books[-1][-1]
    assert all(v[-1] == final for v in books) and set(final) == set(range(n))
    arrivals = []
    for h, history in enumerate(books):
        seen = set()
        log = []
        assert clocks[h] == list(range(1, 4 + len(history)))
        for book in history:
            assert all(final[i] == page for i, page in book.items())
            assert seen < set(book)
            log.append(sorted(set(book) - seen))
            seen = set(book)
        arrivals.append(log)
    seals = [final[i] for i in range(n)]
    # Check the inferred endpoints only AFTER attempting reciprocal matching.
    graph = [[b for a, b in pages if a == h] for h in range(n)]
    ambiguous = 0
    for i, (own, inbound) in enumerate(seals):
        for k, entry in enumerate(inbound):
            t = len(entry) - 1
            compatible = [
                j
                for j, (out, inc) in enumerate(seals)
                if i != j and out[: t + 1] == entry and inc[t] == own[: k + 1]
            ]
            assert graph[i][k] in compatible
            ambiguous += len(compatible) > 1
    print(
        n,
        seed,
        "ambiguous slots",
        ambiguous,
        "last versions",
        sorted(set(c[-1] for c in clocks)),
    )
    return dict(
        n=n,
        seed=seed,
        archive=reference is not None,
        digest=before,
        receiver=n - 1,
        seals=seals,
        arrivals=arrivals,
        addresses=graph,
        ambiguous=ambiguous,
    )


def perturb():
    trial = opening(20, 321)

    def sample(u):
        changed = ((0, ((1, u), *trial[0][1][1:])), *trial[1:])
        _, logs, _, _ = run(0, changed, 2)
        return [logs[19][-1][h][0] for h in range(20)]

    a, b = sample(0), sample(8)
    assert a[1:] == b[1:]
    assert all(
        (i.x, i.q, i.y, i.w) == (-j.x, j.q, j.y, -j.w)
        for i, j in zip(a[0], b[0], strict=True)
    )
    return dict(
        observer=19,
        version=9,
        home=0,
        before=a[0],
        after=b[0],
        other_unchanged=19,
        others_hash=sha256(repr(a[1:]).encode()).hexdigest(),
    )


if __name__ == "__main__":
    archive = json.loads((HERE / "results.json").read_text())["runs"]
    runs = [read(level, s, archive) for level in (0, 1) for s in (321, 881)]
    runs.append(read(1, 20261224, archive))
    out = {"page": "x,q,y,w", "runs": runs, "intervention": perturb()}
    (HERE / "books.json").write_text(json.dumps(out, separators=(",", ":")) + "\n")
