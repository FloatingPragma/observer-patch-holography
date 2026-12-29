"""Price two reciprocal native payments and witness readiness with paid markers."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import gzip
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
SECOND = run_path(str(HERE.parent / "secondary/acquire.py"))
BASE = SECOND["BASE"]
LAB = BASE["LAB"]
X, L, R, M, A = 32676889, 32676876, 32676866, 32670739, 32676894
SITES = (X, L, M, R)


def reserve(bank, ids, sites):
    return LAB["reserve"](bank, [ids[u] for u in sites])


def grant(bank, ids, u):
    LAB["admit"](bank, [ids[u]], limit=0)


def issue(bank, ids, u):
    if not LAB["ATTEMPT"](bank, ids[u]):
        return None
    word = int(bank.words(ids[u])[-1])
    v = LAB["peers"](u)[word]
    return [u, v, word, int(bank.words(ids[v])[-1])]


def price(bank, ids, u):
    test = reserve(bank, ids, [u, u])
    for cost in range(3):
        if cost:
            grant(test, ids, u)
        ticket = issue(test, ids, u)
        if ticket:
            return [cost, *ticket]
    raise AssertionError("Two grants must buy the next door")


def readiness(bank, ids, u, v, m):
    probe = reserve(bank, ids, [m, u])
    pos = int(probe.credit[ids[v]] + probe.debit[ids[v]])
    events = []
    early = issue(probe, ids, u)
    if early:
        events.append(early)
    grant(probe, ids, m)
    events.append(issue(probe, ids, m))
    grant(probe, ids, u)
    events.append(issue(probe, ids, u))
    assert all(events) and [e[1] for e in events].count(v) == 2
    return dict(events=events, received=probe.words(ids[v])[pos:].tobytes().hex())


def cut(bank, ids):
    reverse = {i: u for u, i in ids.items()}
    assert not bank.stock[bank.a.sink]
    return dict(
        books={u: bank.words(ids[u]).tobytes().hex() for u in SITES},
        prices={u: price(bank, ids, u) for u in (X, L)},
        active=[reverse[int(i)] for i in np.flatnonzero(bank.stock > 1)],
        total_issues=int(bank.debit.sum()),
    )


def next_issue(bank, ids):
    before = bank.debit.copy()
    for _ in range(3):
        if bank.settled:
            return None
        bank.advance(limit=1)
        delta = np.flatnonzero(before != bank.debit)
        if delta.size:
            [i] = delta
            assert bank.debit[i] == before[i] + 1
            u = 2 * bank.a.names[i // 2] + int(i % 2)
            op = int(bank.words(i)[-1])
            v = LAB["peers"](u)[op]
            return [u, v, op, int(bank.words(ids[v])[-1])]
    assert bank.settled
    return None


def run(width):
    answer = {}
    for sense in (-1, 1):
        standard, ids, ref = BASE["mounted"](width, sense, "flight", X)
        original = LAB["book"](standard)
        assert not {L, M, R}.intersection(original)
        assert int(standard.stock[ids[M]]) == int(standard.stock[ids[R]]) == 1
        hand = standard.a.hand.copy()
        for u, v in ((L, X), (M, L), (R, X)):
            hand[ids[u]] = LAB["peers"](u).index(v)

        def flight(ready):
            h = hand.copy()
            h[ids[X]] = LAB["peers"](X).index(ready)
            bank = SECOND["blank"](
                replace(standard.a, stock=standard.opening_stock.copy(), hand=h)
            )
            arrived, words = BASE["travel"](bank, ids, [1940])
            assert words == original and not np.any(arrived.known)
            return arrived

        caught = flight(L)
        arms = SECOND["candidates"](caught, ids)
        assert all(
            BASE["capacity"](b) == BASE["capacity"](caught)
            for k, b in arms.items()
            if k != "vacant"
        )
        vacant = reserve(arms["vacant"], ids, [X])
        grant(vacant, ids, X)
        vacant.advance()
        assert vacant.settled and np.array_equal(vacant.hand, caught.hand)
        copied = flight(A)
        arms.update(quiet=caught, other=caught, copied=copied)
        rows = {}
        genuine_middle = None
        for key, parent in arms.items():
            at = None if key == "quiet" else L if key in ("other", "copied") else X
            bank = reserve(parent, ids, [at] if at is not None else [])
            before = cut(bank, ids)
            if at is not None:
                grant(bank, ids, at)
            cuts = [cut(bank, ids)]
            markers = {}
            tickets = []
            for index in range(3):
                if key == "flight":
                    delta = bank.stock - vacant.stock
                    site = (X, L, X)[index]
                    assert (
                        np.flatnonzero(delta).tolist() == [ids[site]]
                        and delta[ids[site]] == 1
                    )
                for source, dest, marker in ((X, L, M), (L, X, R)):
                    if (
                        index < 2
                        and LAB["peers"](source)[bank.hand[ids[source]]] == dest
                        and bank.stock[ids[source]] >= 1
                    ):
                        markers[f"{index}/{source}"] = readiness(
                            bank, ids, source, dest, marker
                        )
                if key == "flight" and index == 1:
                    genuine_middle = (bank.stock.tobytes(), bank.hand.tobytes())
                if key == "copied" and index == 0:
                    assert genuine_middle == (bank.stock.tobytes(), bank.hand.tobytes())
                if index == 2 or (key == "copied" and index == 1):
                    break
                ticket = next_issue(bank, ids)
                if not ticket:
                    break
                tickets.append(ticket)
                cuts.append(cut(bank, ids))
            rows[key] = dict(
                before=before, funded=at, cuts=cuts, markers=markers, tickets=tickets
            )
        answer[sense] = dict(ref=ref, rows=rows)
    return answer


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    data = run(3)
    assert data == run(4)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print(
        "Both collars agree on two circulation senses, seven preparations and witness orders."
    )
