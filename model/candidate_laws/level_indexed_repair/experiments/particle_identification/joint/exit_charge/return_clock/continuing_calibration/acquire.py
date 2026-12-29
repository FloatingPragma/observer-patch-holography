"""Read one uninterrupted sequence of ordinary releases from the signed opening."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parents[1] / "acquire.py"))
S, RING, RIM = (LAB[k] for k in ("sphere", "RING", "RIM"))
SOURCES = [i for i in range(6) for _ in range(8)] + [2, 5, 1, 3, 0, 4] * 4


def acquire(width, *, price_catchers=False):
    mesh, ids, stock = LAB["apparatus"](width)
    physical = {v: u for u, v in ids.items()}
    hands = np.zeros_like(mesh.hand)
    for i, u in enumerate(RING):
        step = 1 if i % 3 < 2 else -1
        hands[ids[u]] = S.chart(u).index(RING[(i + step) % 6])
    start = S.Settlement(replace(mesh, stock=stock, hand=hands)).advance()
    funds = [ids[RING[i]] for i in SOURCES]
    bank = S.reserve(start, funds)
    roster, frames = {}, []
    assay_roster = {}
    panels = []
    collectors = set()

    def assay():
        sites = LAB["PROBE"]["prices"]
        panels.append(sites(bank, ids, RIM, assay_roster, through_cost=True))

    if price_catchers:
        assay()
    for fund in funds:
        before = bank.credit + bank.debit
        S.advance_reserved(bank, [fund])
        assert bank.settled and all(bank.stock[ids[u]] == 1 for u in RING)
        books = {}
        for j in np.flatnonzero(bank.credit + bank.debit != before):
            u = physical[j]
            doors = list(S.chart(u))
            incoming = [physical[k] for k in bank.priority[j] if k >= 0]
            assert set(incoming) == {v for v in doors if not S.drain(v // 2)}
            roster[u] = [doors, incoming]
            words = bank.words(j)[before[j] :].tobytes()
            for b in words:
                if b < 3:
                    v = doors[b]
                    if S.drain(v // 2):
                        collectors.add(v)
                        assert bank.near[j, b] == mesh.sink
                    else:
                        assert bank.near[j, b] == ids[v]
            books[u] = words.hex()
        frames.append(books)
        if price_catchers:
            assay()
    if price_catchers:
        return dict(panels=panels, roster=assay_roster, collectors=sorted(collectors))
    return dict(
        ring=RING,
        rim=RIM,
        initial=[int(hands[ids[u]]) for u in RING],
        roster=roster,
        sources=SOURCES,
        frames=frames,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    for price_catchers, name in ((False, "books.json.gz"), (True, "tasks.json.gz")):
        data = acquire(10, price_catchers=price_catchers)
        assert data == acquire(14, price_catchers=price_catchers)
        raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        path = HERE / name
        if sys.argv[1:] and not path.exists():
            with path.open("xb") as f:
                f.write(gzip.compress(raw, mtime=0))
        assert gzip.decompress(path.read_bytes()) == raw
    print("72 consecutive releases agree on collars 10 and 14.")
