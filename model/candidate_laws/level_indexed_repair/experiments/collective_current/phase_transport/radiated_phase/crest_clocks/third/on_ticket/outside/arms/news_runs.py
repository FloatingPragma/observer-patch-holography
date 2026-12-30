"""Independently switch four local writers, then reprice contacts on separate copies."""

import json
import lzma
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))["LAB"]
WIDE = LAB["LAB"]["WIDE"]
F, R, B, P = 62737, 62742, 62832, 63112
WRITERS = ((F, P, 1), (R, F, 2), (F, R, 4), (B, F, 8))
READERS = {F, R, B, P}


def launch(rev, settings):
    bank, coords, _ = WIDE(52, bool(rev))
    name = {i: 2 * int(bank.a.names[i // 2]) + i % 2 for i in range(bank.a.sink)}
    ix = {u: i for i, u in name.items()}
    rig = LAB["RIG"]
    centre = coords[rig["CENTRE"]]
    near = rig["layout"](202, LAB["THREE"]["paths"](2))[2]
    tick = 3 + list(bank.priority[centre]).index(coords[near(rig["CENTRE"])[1]])
    authored = []
    remaining = [(ix[u], 3 + list(bank.priority[ix[u]]).index(ix[v]), bit)
                 for u, v, bit in WRITERS if settings & bit]

    def advance():
        bank.advance(limit=1, reverse=bool(rev))
        for i, op, bit in remaining.copy():
            word = bank.words(i)
            if any(int(t) % 8 == op for t in word):
                assert not int(bank.mask[i]) & bit
                bank.mask[i] |= bit
                authored.append([name[i], bit, len(word)])
                remaining.remove((i, op, bit))

    # Match the original purchase cut. The four writers use only local
    # receipts. The cut controls the later purchase and never dates a signal.
    while not any(int(t) % 8 == tick for t in bank.words(centre)):
        assert not bank.settled
        advance()
    for _ in range(88):
        advance()
    assert not remaining
    chart = {u: [[name[int(v)] for v in m[ix[u]]] for m in (bank.near, bank.priority)]
             for u in READERS}
    return bank, ix, chart, authored


def acquire(rev, settings):
    bank, ix, chart, authored = launch(rev, settings)
    from continuation import reserve, advance_reserved

    books = {}
    for site in ([None, F, R, B] if settings == 15 else [None]):
        grants = {} if site is None else {ix[site]: 96}
        copy = reserve(bank, grants)
        advance_reserved(copy, grants, reverse=bool(rev))
        assert copy.settled
        books["zero" if site is None else f"{site}/96"] = {
            u: copy.words(ix[u]).tobytes().hex() for u in READERS
        }
    return dict(chart=chart, authored=authored, books=books)


def check(record):
    rows = {f"{rev}/{bits}": acquire(rev, bits) for rev in (0, 1) for bits in range(16)}
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "news.json.xz"
    if record:
        with file.open("xb") as dst:
            dst.write(lzma.compress(raw))
    assert lzma.decompress(file.read_bytes()) == raw
    print("32 exposures and six purchases reproduced")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only to create a missing archive.")
    check("--record" in sys.argv)
