"""Settle every opening again and compare the monitors with signed payment paths."""
from collections import deque
from dataclasses import replace
from hashlib import sha256
from itertools import permutations
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
records = run_path(str(HERE / "reports.py"))["records"]


def histories(app, tapes, watched):
    """Match each receipt to the next issue on its directed contact."""
    routes = {u: list(map(int, app.near[u])) for u in tapes}
    slots = {u: list(map(int, app.priority[u])) for u in tapes}
    channels = {(u, v): deque() for u in tapes for v in routes[u] if v in tapes}
    marks = {u: [0] * len(watched) for u in tapes}
    columns = {u: [] for u in watched}
    which = {u: k for k, u in enumerate(watched)}
    pos = dict.fromkeys(tapes, 0)
    ready = deque(tapes)
    while ready:
        u = ready.popleft()
        book = tapes[u]
        while pos[u] < len(book):
            word = book[pos[u]]
            code = word & 7
            if code < 3:
                v = routes[u][code]
                if v in tapes:
                    queue = channels[u, v]
                    if not queue:
                        ready.append(v)
                    queue.append((word >> 3, tuple(marks[u])))
            else:
                queue = channels[slots[u][code - 3], u]
                if not queue:
                    break
                mask, seen = queue.popleft()
                assert mask == word >> 3
                for c, value in enumerate(seen):
                    if value > marks[u][c]:
                        marks[u][c] = value
                if u in which:
                    marks[u][which[u]] += 1
                    columns[u].append(tuple(marks[u]))
            pos[u] += 1
    assert all(pos[u] == len(t) for u, t in tapes.items())
    assert not any(channels.values())
    return columns


def backwards(app, books, origin, receipt, source):
    """Expand a receipt past independently, pulling only the required prefixes."""
    need = deque([(origin, receipt)])
    pulled = {}
    while need:
        v, count = need.popleft()
        if count <= pulled.get(v, 0):
            continue
        pulled[v] = count
        incoming = [0, 0, 0]
        for word in books[v]:
            code = word & 7
            if code >= 3:
                incoming[code - 3] += 1
                count -= 1
                if not count:
                    break
        assert count == 0
        for slot, ticket in enumerate(incoming):
            if not ticket:
                continue
            u = int(app.priority[v, slot])
            door = list(app.near[u]).index(v)
            credit = 0
            for word in books[u]:
                code = word & 7
                credit += code >= 3
                if code == door:
                    ticket -= 1
                    if not ticket:
                        break
            assert ticket == 0
            need.append((u, credit))
    return pulled.get(source, 0)


def verify(rec, prepare, settlement, swap):
    app = prepare(rec["level"], placement=1, seed=rec["seed"], stock=rec["stock"],
                  reverse_priority=rec["reverse_priority"])
    stock = app.stock.copy()
    stock[0] = 4
    app = replace(app, stock=stock)
    watched = [0, *sorted(map(int, app.near[0]))]
    assert watched == rec["observers"]
    assert len(set(watched)) == 4 and all(app.active[u] for u in watched)
    for u in watched[1:]:
        assert list(app.near[u]).count(0) == 1
    assert [list(app.priority[0]).index(i) for i in watched[1:]] == rec["rank"]
    assert json.loads(json.dumps([app.address(h) for h in watched])) == rec["addresses"]
    base = settlement(app).advance()
    assert base.settled
    tapes = {h: base.words(h).tobytes() for h in range(app.sink) if app.active[h]}
    assert [tapes[h].hex() for h in watched] == rec["signed"]
    assert sum(map(len, tapes.values())) == rec["entries"]
    digest = sha256()
    for h, data in tapes.items():
        digest.update(h.to_bytes(4, "little") + len(data).to_bytes(8, "little") + data)
    assert digest.hexdigest() == rec["bank"]

    columns = histories(app, tapes, watched)
    for i, peer in enumerate(watched[1:]):
        replica, idx = swap(app, 0, peer)
        assert all(app.address(h) == replica.address(idx[h]) for h in tapes)
        for reverse in (False, True):
            bank = settlement(replica).advance(reverse=reverse)
            assert bank.settled
            assert all(bank.words(idx[h]).tobytes() == tapes[h] for h in tapes)
            for k, (u, v) in enumerate(((0, peer), (peer, 0))):
                marks = [r["latestForeignCredit"] for r in bank.journal(idx[u])
                         if r["kind"] == "credit"]
                assert marks == rec["pairs"][i][k]
                assert marks == [row[watched.index(v)] for row in columns[u]]

    if "cross" in rec:
        for (u, v), answer in zip(permutations(watched[1:], 2), rec["cross"], strict=True):
            assert answer == [row[watched.index(u)] for row in columns[v]]
            for k in (1, 9, 37, 75):
                if k <= len(answer):
                    assert backwards(app, tapes, v, k, u) == answer[k - 1]


def main():
    sys.path.insert(0, str(HERE.parents[3]))
    from engine import Settlement, prepare
    swap = run_path(str(HERE.parent / "nearby.py"))["swap"]
    for rec in records():
        verify(rec, prepare, Settlement, swap)
        print(rec["level"], rec["seed"], rec["reverse_priority"], rec["entries"])


if __name__ == "__main__":
    main()
