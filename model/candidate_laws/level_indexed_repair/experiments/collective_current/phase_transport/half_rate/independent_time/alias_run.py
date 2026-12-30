"""Independently enumerate physical openings and mount every survivor on Level 5."""
from dataclasses import replace
import gzip
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "rim_run.py"))


def starts(chart, units):
    # The measured centre on Level 5, in native addresses. Try every door
    # and holding before asking which contacts they actually pay.
    inputs = ((), (2034, 2036, 2032), (1995, 1993), (2034, 1998))
    outputs = ({2045, 1997}, {1616}, {1941, 2043, 1937}, {2010})
    even = tuple(u for u in units if u % 2 == 0)
    for amounts in product(range(4), repeat=4):
        for doors in product(range(3), repeat=7):
            pending = {u: n for u, n in zip(even, amounts, strict=True) if n}
            hands = dict(zip(units, doors, strict=True))
            for t in range(10):
                next_jobs = dict.fromkeys(inputs[t % 4], 1)
                paid = set()
                for u, count in pending.items():
                    for _ in range(count):
                        v = chart[u][0][hands[u]]
                        hands[u] = (hands[u]+1) % 3
                        if v in hands:
                            next_jobs[v] = next_jobs.get(v, 0)+1
                        else:
                            paid.add(v)
                if paid != outputs[t % 4]:
                    break
                pending = next_jobs
            else:
                yield amounts, doors


def launch(parent, nodes, units, amounts, doors):
    stock = parent.a.stock.copy()
    hand = parent.a.hand.copy()
    for i, u in enumerate(units):
        stock[nodes[u]] = 1 + (0 if u % 2 else amounts[i//2])
        hand[nodes[u]] = doors[i]
    return type(parent)(replace(parent.a, hand=hand, stock=stock))


def main():
    _, readers, rings, chart, sites = LAB["DESIGN"]["layout"](5)
    table = list(LAB["DESIGN"]["designs"](6))[2]
    parent, nodes, _ = LAB["LAB"]["prepare"](5, False, chart, sites, rings, "---", table)
    units = rings[1][:7]
    data = []
    for amounts, doors in starts(chart, units):
        b = launch(parent, nodes, units, amounts, doors)
        shots = [LAB["probe"](b, nodes, [], rings[1], readers[1], chart, False, k, r, 2)
                 for r in (0, 1) for k in (3, 4)]
        u = nodes[1941]
        while sum(int(w) % 8 == 0 for w in b.words(u)) < 5:
            assert not b.settled
            b.advance(limit=1)
        bids = {str(v): LAB["PRICE"]["purchase"](b, nodes[v], False) for v in units}
        b.advance()
        assert b.settled
        books = {str(v): b.words(j).tobytes().hex() for v, j in nodes.items()}
        data.append([amounts, doors, books, shots, bids])
    assert len(data) == 96
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "aliases.json.gz"
    if sys.argv[1:] == ["--record"] and not file.exists():
        with file.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(file.read_bytes()) == raw
    print(len(data), sha256(raw).hexdigest())


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    main()
