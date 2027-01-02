"""Acquire single-surplus payments and serial controls for FOURTH_PRICE.md."""

from collections import Counter, defaultdict
from dataclasses import replace
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE / "load.py"))
PATH = HERE / "fourth_price.json.gz"


def plan(links, start):
    """Select launches by predicted coverage. The reader checks actual signed words."""
    doors = start.copy()
    paid = set()
    targets = defaultdict(set)
    grants = []
    for turn in range(100):
        todo = []
        for u, row in links.items():
            joined = set()
            for v in row:
                if len(targets[v, u]) >= 2:
                    joined.update(targets[v, u])
            if len(joined) < 3 or any((u, k) not in paid for k in range(3)):
                todo.append((sha256(f"{turn}/{u}".encode()).digest(), u))
        if not todo:
            return grants
        for order, v in sorted(todo)[: min(192, max(16, len(todo) // 2))]:
            choices = [u for u in links[v] if u in links]
            u = choices[order[0] % len(choices)]
            grants.append(u)
            while u in links:
                k = doors[u]
                paid.add((u, k))
                doors[u] = (k + 1) % 3
                v = links[u][k]
                if v in links:
                    targets[u, v].add(doors[v])
                u = v
    raise ArithmeticError("Incomplete coverage")


def fill(links, hand, seats):
    """Reach every original empty seat via isolated payments from full neighbours."""
    empty = set(seats)
    doors = hand.copy()
    grants = []
    while empty:
        v = min(empty)
        u = min(links[v], key=lambda h: (links[h].index(v) - doors[h]) % 3)
        assert u not in seats
        grants.append(u)
        while u in links and u not in empty:
            k = doors[u]
            doors[u] = (k + 1) % 3
            u = links[u][k]
        empty.discard(u)
    return grants


def acquire():
    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import advance_reserved, reserve
    from engine import Settlement
    from opening import prepare

    sink, links, hand, _, arrays, menu = BASE["PLAN"]["setup"]()
    raw = decompress((HERE / "load.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == BASE["DIGEST"]
    results = []
    for rev, trials in json.loads(raw):
        a = prepare(202, 0, stock=1, seed=1477, reverse_priority=rev)
        assert sink == a.sink
        assert all(list(a.near[u]) == links[u] and a.hand[u] == hand[u] for u in links)

        def opening(size):
            stock = a.stock.copy()
            stock[sorted(arrays[size])] = 0
            bank = Settlement(replace(a, stock=stock))
            bank.advance(reverse=rev)
            assert bank.settled and not len(bank.tape)
            return bank

        def serial(bank, grants):
            start = bank.debit + bank.credit
            b = reserve(bank, grants)
            for u in grants:
                advance_reserved(b, [u], reverse=rev)
                assert b.settled
            assert not b.remaining
            return [
                [u, b.words(u)[start[u] :].tobytes().hex()]
                for u in links
                if b.debit[u] + b.credit[u] > start[u]
            ]

        # Match low through top-up and branch before its old probe launches.
        [old] = [words for r, name, words, _ in trials if (r, name) == (9, "low")]
        batch = Counter(menu["low"])
        b = reserve(opening(9), batch + Counter(arrays[9]))
        advance_reserved(b, batch, reverse=rev)
        assert b.settled
        cut = b.debit + b.credit
        advance_reserved(b, sorted(arrays[9]), reverse=rev)
        assert b.settled and not b.remaining
        assert old == [
            [u, int(cut[u]), b.words(u).tobytes().hex()]
            for u in links
            if b.debit[u] or b.credit[u]
        ]
        grants = plan(links, {u: (hand[u] + int(b.debit[u])) % 3 for u in links})
        print("Reverse", rev, "calibration launches", len(grants), flush=True)
        records = serial(b, grants)
        controls = []
        for r, name, _, _ in trials:
            if name != "blank":
                one = sorted(Counter(menu[name]).elements())
                controls.append([r, name, serial(opening(r), one)])
        assay = fill(links, hand, arrays[9])
        filled = serial(opening(9), assay)
        results.append([rev, grants, records, controls, assay, filled])
    return results


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates an absent archive.")
    raw = json.dumps(acquire(), separators=(",", ":")).encode()
    print(len(raw), sha256(raw).hexdigest())
    if sys.argv[1:]:
        with PATH.open("xb") as stream:
            stream.write(compress(raw, mtime=0))
    assert decompress(PATH.read_bytes()) == raw
