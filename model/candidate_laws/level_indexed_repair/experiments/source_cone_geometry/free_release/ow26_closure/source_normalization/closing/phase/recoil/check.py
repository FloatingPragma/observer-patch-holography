"""Compare one new grant at 2 and one at 48 using a common second call at V."""

from collections import Counter
from functools import cache
from pathlib import Path
from runpy import run_path
from hashlib import sha256
from types import FunctionType
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
M = run_path(str(HERE.parent / "menu.py"))
N = M["N"]
P = M["P"]
C = P["C"]
U, V = M["U"], M["V"]
R = M["R"]
ARMS = ("paid", "blank")
ORDERS = ("joint", "serial")
PEERS = (U, 120)
DONORS = (2, 48)


def outputs():
    left, mid = R[str(V)]["doors"][1:]
    return left, R[str(mid)]["doors"][1]


def singles():
    raw = gzip.decompress((N["HERE"] / "menu.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == M["DIGEST"]
    return json.loads(raw)["jobs"]


def acquire():
    import numpy as np

    lab = run_path(str(C["HERE"].parent / "acquire.py"))["SHELL"]
    from sphere202 import CONFIG

    data = {"roots": CONFIG, "extra": {}}
    solo = singles()

    def visit(arm, done, mesh, loc, reverse):
        from continuation import reserve, advance_reserved

        entry = done.credit + done.debit
        v = loc(V)

        def books(trial, initial=entry, first=False):
            assert (first or trial.settled) and trial.stock[mesh.sink] == 0
            after = trial.debit + trial.credit
            assert after[mesh.sink] == initial[mesh.sink]
            pages = {}
            for q in np.flatnonzero(after != initial):
                j = int(q)
                h = str(2 * mesh.names[j // 2] + j % 2)
                pages[h] = (
                    trial.words(j)[int(initial[j]) : int(after[j])].tobytes().hex()
                )
                roster = {
                    "doors": list(lab["RIG"]["chart"](int(h))),
                    "incoming": [
                        2 * mesh.names[int(k) // 2] + int(k) % 2
                        for k in mesh.priority[j]
                        if k >= 0
                    ],
                }
                if h in R:
                    assert R[h] == roster
                else:
                    assert data["extra"].setdefault(h, roster) == roster
            return pages

        def probe(bank, condition):
            assert bank.settled
            for end in outputs():
                k = loc(end)
                test = reserve(bank, [k])
                advance_reserved(test, [k], limit=0)
                while not test.settled and test.debit[k] == bank.debit[k]:
                    test.advance(limit=1, reverse=reverse)
                fresh = books(test, bank.credit + bank.debit, True)
                modes = data.setdefault("work", {}).setdefault(condition, {})
                assert modes.setdefault(str(end), fresh) == fresh

        probe(done, "before")
        for donor in DONORS:
            for order in ORDERS:
                x = loc(donor)
                trial = reserve(done, [x, v])
                if order == "serial":
                    advance_reserved(trial, [x], reverse=reverse)
                    assert books(trial) == solo[str(donor)]
                    probe(trial, "solo")
                    advance_reserved(trial, [v], reverse=reverse)
                else:
                    advance_reserved(trial, [x, v], reverse=reverse)
                assert not trial.remaining
                funded = done.funding_log.copy()
                for j, offset in ((x, 0), (v, 2 if order == "serial" else 0)):
                    key = (j, int(entry[j]) + offset)
                    funded[key] = (*funded.get(key, ()), 1)
                assert trial.funding_log == funded
                pages = books(trial)
                probe(trial, "pair")
                marks = [
                    trial.front[i, : int(trial.credit[loc(u)])].tolist()
                    for i, u in enumerate((peer, V))
                ]
                row = data.setdefault(str(donor), {}).setdefault(order, {})
                assert row.setdefault("pages", pages) == pages
                assert row.setdefault(arm, {}).setdefault(str(peer), marks) == marks

    # Reuse the registration procedure with only the even monitor changed.
    old = N["acquire"]
    for peer in PEERS:
        register = FunctionType(old.__code__, old.__globals__ | {"U": peer})
        base = register(V, visit)
        if peer == U:
            assert base == json.loads((N["HERE"] / "marks.json").read_text())
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


DIGEST = "13bfcff129b62422a20a159d7b48c7fef8075269aecae8d3e1394d7463ed5ebc"


def routes(pages, roster, donor, serial):
    # A grant or receipt uniquely enables the next issue, or is terminal.
    C["P"]["ledger"](pages, roster)
    sent, heard = Counter(), Counter()
    book = {}
    successor = {}
    for k, tape in pages.items():
        u = int(k)
        words = list(bytes.fromhex(tape))
        assert max(words) < 6
        if u in (donor, V):
            words.insert(2 if serial and u == V else 0, 6)
        book[u] = tuple(words)
        previous = None
        for b in words:
            if b >= 3:
                assert previous is None
                if b == 6:
                    previous = (None, u, 0)
                else:
                    v = roster[k]["incoming"][b - 3]
                    heard[v, u] += 1
                    previous = (v, u, heard[v, u])
            else:
                assert previous is not None
                v = roster[k]["doors"][b]
                sent[u, v] += 1
                successor[previous] = (u, v, sent[u, v])
                previous = None
        assert (previous is not None) == (u in outputs())
    assert sent == heard and sent.total() == len(successor)
    paths = {}
    for caller in (donor, V):
        t = (None, caller, 0)
        path = [caller]
        while t in successor:
            t = successor.pop(t)
            path.append(t[1])
        paths[caller] = path
    assert not successor
    return book, paths


def distance(config, roster, changed):
    # Collapse both lanes, including opposite-lane shortcuts.
    law = next(p for p in C["HERE"].parents if p.name == "level_indexed_repair")
    peer = run_path(
        str(law.parents[1] / "experiments/mamenas_visser_formation/reader.py")
    )["peer"]

    @cache
    def near(u):
        return [peer(config, 202, u, i)[0] for i in range(3)]

    for k, r in roster.items():
        assert r["doors"] == [2 * v + 1 - int(k) % 2 for v in near(int(k) // 2)]
    reached = {V // 2}
    for i in range(15):
        assert all(u // 2 not in reached for u in changed)
        reached |= {v for u in reached for v in near(u)}
    assert {u for u in changed if u // 2 in reached} == {2}


def check():
    raw = gzip.decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    if sys.argv[1:]:
        assert acquire() == raw
    data = json.loads(raw)
    roster = R | data["extra"]
    solo = singles()
    left, right = outputs()
    mid = R[str(V)]["doors"][2]
    assert (
        48 in C["RIM"]
        and str(left).endswith("576134")
        and str(right).endswith("152167")
    )
    books = {}
    for donor in DONORS:
        for order in ORDERS:
            row = data[str(donor)][order]
            pages = row["pages"]
            serial = order == "serial"
            book, paths = routes(pages, roster, donor, serial)
            books[donor, order] = book
            if serial:
                assert all(pages[k].startswith(w) for k, w in solo[str(donor)].items())
                assert solo[str(donor)][str(V)] == "0401"
            assert book[V] == ((4, 1, 6, 2) if serial else (6, 1, 4, 2))
            assert book[left] == (4,) and book[right] == (5,)
            assert paths[V] == ([V, mid, right] if serial else [V, left])
            assert paths[donor].count(V) == 1
            assert paths[donor][-2 if serial else -3 :] == (
                [V, left] if serial else [V, mid, right]
            )
            assert paths[donor].index(V) == (99 if donor == 2 else 105)
            assert book[mid] == (3, 1)
            for arm in ARMS:
                old = M["previous"](arm)
                allwords = {str(u): t.hex() for u, t in old.items()}
                for k, t in pages.items():
                    allwords[k] = allwords.get(k, "") + t
                for peer in PEERS:
                    assert (
                        P["witness"](roster, allwords, (peer, V)) == row[arm][str(peer)]
                    )
                assert row[arm][str(U)] == [
                    [0] * 105,
                    [94, 97, 103 if arm == "paid" else 102],
                ]
                mark = row[arm]["120"][1]
                assert mark == [39, 42, 45 if donor == 2 else 46]
                # Unequal coefficients. One component zero at left, one at right.
                reaction = int(book[V][0] == 6 and mark[-1] == 45)
                assert reaction == int(book[V][0] == 6 and 6 in book.get(2, ()))
                assert (
                    sum(1 + (u == 2) for u, p in paths.items() if p[-1] == right)
                    == 1 + reaction
                )

    def diff(a, b):
        return {k for k in a.keys() | b.keys() if a.get(k) != b.get(k)}

    for donor in DONORS:
        assert diff(*(books[donor, o] for o in ORDERS)) == {V}
    changes = [diff(*(books[i, o] for i in DONORS)) for o in ORDERS]
    assert changes[0] == changes[1] and len(changes[0]) == 13 and V not in changes[0]
    distance(data["roots"], roster, changes[0])
    for condition in ("before", "solo", "pair"):
        for end in outputs():
            fresh = data["work"][condition][str(end)]
            if condition == "pair" or (condition == "solo" and end == left):
                to = roster[str(end)]["doors"][0]
                assert fresh == {str(end): "00", str(to): "03"}
                C["P"]["ledger"](fresh, roster)
            else:
                assert not fresh
    print(
        "2 and 48 swap terminal assignments with V. Work 00, 10, 11. Contact separation 15. Peer 120 gives 45 or 46."
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--acquire"]):
        raise SystemExit("Enable assertions. Use --acquire for native registration.")
    check()
