"""Match native work sales and watches around the third contact in both orientations."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
G = run_path(str(HERE / "check.py"))
SHA = "49e0a3cd87b11af5863f4f1a9b3598d62c66acd84a67ee576dea90cfffe684ff"


def fourth_arrival():
    counts = Counter()
    for _, pr, b, _ in G["rotations"]():
        paid = G["D"]["routes"](pr, b)
        for u, v in ((0, 1), (7, 4)):
            h = next(x for x in b[u] if x < 3)
            from_sponsor = [
                (k + 1, r + 1, s + 1) for k, (r, w, s) in enumerate(paid[v]) if w == u
            ]
            assert from_sponsor[2][2] == 9 - h
            assert paid[u][0] == (9, v, 6 if v == 1 else 5)
            assert from_sponsor[2][1] == (6 - int(pr) if v == 1 else 5)
            if v == 1:
                credits, entries, _ = zip(
                    *from_sponsor[int(pr) : int(pr) + 4], strict=True
                )
                assert [j - credits[0] for j in credits] == [0, 1, 3, 4]
                assert entries == ((3, 5, 9, 11) if pr else (1, 3, 6, 9))
        counts[pr] += 1
    assert counts == {False: 180, True: 180}


def check():
    raw = decompress((HERE / "jobs.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == SHA
    books = {}
    watches = Counter()
    paid = {}
    keys = set()
    for pr, h, fill, v, direct, st, j, q in json.loads(raw):
        assert v in (8, 23)
        a = 8 == v
        i = 1 if a else 4
        u = 0 if a else 7
        key = (pr, tuple(fill), v)
        hand = h[u]
        keys.add((*key, h[0], h[7], direct))
        assert len(q) == 11 and len(j) == (9 if a else 7)
        assert q[-1]["kind"] == "credit" and q[-1]["clock"]["credit"] == 1
        sent = q[9 - hand]
        assert sent["contact"] == [q[0]["owner"], 2, 3]
        n = 6 - int(pr) if a else 5
        recv = j[n]
        reply = j[7 if a else 6]
        assert recv["kind"] == "credit" and recv["contact"] == sent["contact"]
        assert reply["kind"] == "debit" and reply["contact"] == q[-1]["contact"]
        assert reply["contact"] == [j[0]["owner"], 0, 1]
        for book in (j, q):
            credit = 0
            for k, p in enumerate(book):
                credit += int(p["kind"] == "credit")
                assert p["version"] == k and p["clock"] == dict(
                    credit=credit, sector=credit % 3, laps=credit // 3
                )
        ticks = reply["clock"]["credit"] - recv["clock"]["credit"]
        assert ticks == int(a and pr)
        watches[v, pr, ticks] += 1
        if direct:
            assert j[1]["peerFirstGateway"] == (0, 1, 7)[hand]
            assert q[-1]["latestForeignCredit"] == reply["clock"]["credit"]
        else:
            assert not any("peerFirstGateway" in x for x in j)
            assert books.setdefault(key, j) == j
        assert paid.setdefault(key, st) == st
        count = 2 if a else 1
        assert [x[0] for x in st] == [4, 4 + count, 4 + 2 * count]
        for step, (cut, prices, pages) in enumerate(st):
            free = count if step == 1 else 0
            assert prices == [0] * free + [1] * (3 - free)
            offset = count if step == 2 else 0
            expected = {str(v): bytes((offset + k) % 3 for k in range(3)).hex()}
            P = G["D"]["P"]
            for peer in P["NEAR"][i]:
                expected[str(peer)] = bytes([3 + P["slots"](pr)[peer].index(v)]).hex()
            assert pages == expected
    assert keys == set(
        product(
            (False, True),
            ((), (21,), (38,), (21, 38)),
            (8, 23),
            range(3),
            range(3),
            (False, True),
        )
    )
    assert len(books) == len(paid) == 16 and sum(watches.values()) == 288
    fourth_arrival()
    print("Three jobs per copy", watches)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
