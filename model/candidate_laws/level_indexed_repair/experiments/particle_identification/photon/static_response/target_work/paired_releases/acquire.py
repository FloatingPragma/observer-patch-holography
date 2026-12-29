"""Record ordinary single and paired releases and separately purchased catcher jobs."""

from dataclasses import replace
from itertools import combinations, combinations_with_replacement, product
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "acquire.py"))
S = LAB["S"]
RING, RIM = LAB["RING"], LAB["RIM"]
SINGLES = [(s,) for s in range(6)]
PAIRS = list(combinations_with_replacement(range(6), 2))
PROBE_OPENINGS = range(0, 729, 73)


def acquire(width):
    mesh, ids, _ = LAB["LAB"]["apparatus"](width)
    outside = [v for r, t in zip(RING, RIM, strict=True) for v in S.chart(t) if v != r]
    sites = [*RING, *RIM, *outside]
    assert len(set(sites)) == 24 and all(not S.drain(u // 2) for u in sites)
    local = [ids[u] for u in sites]
    names = {v: u for u, v in ids.items()}
    chart = {}
    for i, u in zip(local, sites, strict=True):
        ports = list(S.chart(u))
        assert list(mesh.near[i]) == [
            mesh.sink if S.drain(v // 2) else ids[v] for v in ports
        ]
        chart[u] = [ports, [names[v] for v in mesh.priority[i] if v >= 0]]
    hand = np.zeros_like(mesh.hand)
    for i, t in enumerate(RIM):
        hand[ids[t]] = S.chart(t).index(outside[2 * i])
        for v in outside[2 * i : 2 * i + 2]:
            hand[ids[v]] = S.chart(v).index(t)
    resident = np.zeros_like(mesh.stock)
    resident[local[:6]] = 1

    def shot(grants, prefunded=False):
        stock = resident.copy()
        for i in grants:
            stock[local[i]] += 1
        if prefunded:
            stock[local[6:12]] = 1
        bank = S.Settlement(replace(mesh, hand=hand.copy(), stock=stock)).advance()
        assert bank.settled
        books = {}
        for i, v in enumerate(local):
            word = bank.words(v).tobytes()
            if word:
                books[i] = word.hex()
        assert sum(len(w) // 2 for w in books.values()) == len(bank.tape)
        return bank, books

    def tasks(bank):
        return [LAB["challenge"](bank, ids, u) for u in sites[6:]]

    singles, pairs, controls, prices, held = [], [], {}, {}, {}
    larger = [g for k in range(3, 7) for g in combinations(range(6), k)]
    for n, opening in enumerate(product(range(3), repeat=6)):
        hand[local[:6]] = opening
        singles.append([shot(s)[1] for s in SINGLES])
        panels = []
        for k, pair in enumerate(PAIRS):
            bank, books = shot(pair)
            panels.append(books)
            if n in PROBE_OPENINGS and pair[0] == 0:
                prices[f"{n}/{k}"] = tasks(bank)
        pairs.append(panels)
        if n in PROBE_OPENINGS:
            controls[n] = [shot(s, prefunded=True)[1] for s in SINGLES]
            held[n] = [shot(g)[1] for g in larger]
    cold, blank = shot(())
    assert not blank
    return {
        "books.json.gz": dict(
            sites=sites,
            chart=chart,
            singles=singles,
            pairs=pairs,
            funded=controls,
            prices=prices,
            blank=tasks(cold),
        ),
        "held_books.json.gz": held,
    }


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(4)
    assert data == acquire(6)
    for name, records in data.items():
        raw = json.dumps(records, separators=(",", ":"), sort_keys=True).encode()
        archive = HERE / name
        if sys.argv[1:] and not archive.exists():
            with archive.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(archive.read_bytes()) == raw
    print(
        "Singles, freely cleared pairs and priced jobs match on physical collars 4 and 6."
    )
