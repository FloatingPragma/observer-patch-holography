"""Audit the funded continuations. Use --settle with the native engine for the follow-up."""

from collections import Counter
from dataclasses import replace
from gzip import decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
T = run_path(str(HERE / "timing.py"))
R, A, Q, journal = (T[name] for name in ("R", "A", "Q", "journal"))
DIGEST = run_path(str(HERE / "clock.py"))["LATER"]


def continuations():
    raw = decompress((HERE / "later.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    scans = {}
    for n, scan, key, k, pair in json.loads(raw):
        tag = n, key, k
        assert scan in (0, 1) and scan not in scans.setdefault(tag, {})
        scans[tag][scan] = pair
    for n, key, k, g, layout, prefix, pages, control, _ in T["trials"]():
        if sum(g) != 1:
            continue
        j = g[1]
        pair = scans[n, key, k]
        assert pair[0] == pair[1] and len(pair[0]) == 2
        if j:
            del scans[n, key, k]
        assert len(pair[0][j]) == 12
        for step in pair[0][j]:
            for x, word in R["frame"](layout[2], step).items():
                pages[x] += word
        yield n, key, k, g, layout, prefix, pages, control
    assert not scans


def audit():
    counts = Counter()
    replay = {}
    for n, key, k, g, layout, prefix, pages, control in continuations():
        readers, _, chart, roles, _ = layout
        j = g[1]
        u, c, p, s = readers[j + 1]
        i = 2 * k - 1
        assert roles[j][0] not in (u, c, p, s)
        dates, _, _, route = T["clocks"](layout, pages, control, g, i)
        word = R["marks"](pages[u][len(prefix[u]) :], chart, readers[j + 1])
        short = (n, k, u) == (5, 4, 2018)
        goal = 11 if short else 16
        for r in range(goal):
            w = (s, p)[r % 2]
            a = route[u, i + r, w]
            assert route[w, a, u] == i + r + 1
            assert dates[u, i + r + 1] - dates[u, i + r] == 2
            assert word[r] == 1 - r % 2
        counts[goal] += 2
        if not short:
            assert len(word) == 16
            continue

        assert (i, c, p, s, roles[j][0]) == (7, 2041, 1973, 2023, 2046)
        assert word[11:] == [None, None]

        def payers(x, a):
            return {chart[x][1][v] for v in journal(pages[x])[1][a - 1]}

        def issues(x, a):
            out = journal(pages[x])[0]
            return {
                y for v, y in enumerate(chart[x][0]) if any(i == a for i, _ in out[v])
            }

        def path(*points):
            for (x, a), (y, b) in zip(points, points[1:]):
                assert x != 2046 and route[x, a, y] == b
                assert dates[y, b] - dates[x, a] == 1

        # At P the second payment from 1974 is absent. P's sole issue
        # goes to 1978. Both neighbours then pay P together.
        assert payers(p, 17) == {u, 1974} and payers(p, 19) == {u}
        assert payers(1974, 16) == {p, 1969} and payers(1974, 18) == {p}
        assert payers(p, 20) == {1974, 1978}
        assert issues(1974, 16) == {1971, p} and issues(1974, 18) == {1971}
        assert issues(p, 17) == {1978, u} and issues(p, 19) == {1978}
        path((p, 18), (1974, 18), (1971, 17))
        path((u, 18), (p, 19), (1978, 19), (p, 20), (u, 19))
        path((1974, 19), (p, 20))
        # No handling time assumed for U's novel triple. Compare two
        # paths from the same intake at P, of lengths one and five.
        path((p, 20), (1974, 20), (1969, 20), (1974, 21), (p, 22), (u, 20))
        for a in (19, 20):
            assert payers(u, a) == {c, p, s}
            assert dates[u, a] - dates[u, a - 1] == 4
        replay[key] = prefix, pages
    assert counts == {16: 896, 11: 128} and len(replay) == 64
    print("Matched 2q returns through mark", counts)
    print("U2018 at k=4, marks 11-13 at 22q, 26q, 30q from release, SC then SCP twice.")
    return replay


def settle(replay):
    """Retrospective scan 0. Reserve room for the extra grant, give it only at the cut."""
    import numpy as np

    src = run_path(str(A["A"]["LAB"]["LAB"] / "acquire.py"))
    K = src["PRICE"]["K"]
    _, readers, rings, chart, sites = Q["LAB"]["layout"](5)
    u, _, p, _ = readers[1]
    slot = 3 + chart[u][1].index(p)
    results = Counter()
    for key, (prefix, pages) in replay.items():
        old, nodes, _ = src["prepare"](
            5, False, chart, sites, rings, key, src["SP"]["RIG"]["TABLE"]
        )
        start = old.credit + old.debit

        def pages_match(bank, expected):
            return all(
                bank.words(a)[start[a] :].tobytes() == expected[x]
                for x, a in nodes.items()
            )

        while old.words(nodes[u])[start[nodes[u]] :].tobytes().count(slot) < 4:
            assert not old.settled
            old.advance(limit=1)
        assert pages_match(old, prefix)
        cut = old.credit + old.debit
        # Copy all live fields and all books. The funded full allocation
        # also supplies an independent queue check at settlement.
        stock = old.a.stock.copy()
        stock[nodes[2046]] += 1
        b = type(old)(replace(old.a, stock=stock))
        for name in K["FIELDS"]:
            if name not in ("start", "tape", "front"):
                getattr(b, name)[:] = getattr(old, name)
        b.front[:, : old.front.shape[1]] = old.front
        assert np.all(np.diff(b.start) >= cut)
        for a in np.flatnonzero(cut):
            b.tape[b.start[a] : b.start[a] + cut[a]] = old.words(a)
        send, _ = A["mounting"](K, b)
        assert not send(nodes[2046], True)
        b.advance(limit=32)
        assert pages_match(b, pages)
        b.advance()
        assert b.settled
        a = nodes[2018]
        groups = journal(b.words(a)[cut[a] :].tobytes())[1]
        assert len(groups) in (159, 160)
        cs, primary, triple = (0, 1), (2,), (0, 1, 2)
        assert groups[10:14] == [cs, triple, triple, triple]
        first = next(
            r + 1
            for r in range(12, len(groups) - 1, 2)
            if groups[r : r + 2] == [cs, primary]
        )
        assert first == 25
        results[tuple(groups[14:16])] += 1
    assert results == {((0, 1, 2), (0,)): 57, ((0, 2), (1,)): 7}
    print(
        "Scan 0 to settlement, 159-160 intakes. First later odd CS then P at 25-26. At 15-16",
        results,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--settle"]):
        raise SystemExit(
            "Enable assertions. Optional --settle requires the native engine."
        )
    trials = audit()
    if sys.argv[1:]:
        settle(trials)
