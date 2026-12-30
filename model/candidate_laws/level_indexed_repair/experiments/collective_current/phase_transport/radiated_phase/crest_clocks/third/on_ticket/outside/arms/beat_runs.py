"""Settle striped windows from opening to termination, with no pilot or later funding."""

from dataclasses import replace
import json
import lzma
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE / "acquire.py"))
OPENING = LAB["LAB"]["LAB"]["WIDE"]
F, P, R, B = 62737, 63112, 62742, 62832


def collect(radius, collar, turn):
    # Reuse the opening only. No detector, marks or appointment writer.
    opening = OPENING(radius, collar == 7)[0].a
    from engine import Settlement

    names = {i: 2 * int(opening.names[i // 2]) + i % 2
             for i in range(opening.sink) if opening.active[i]}
    ix = {u: i for i, u in names.items()}
    if turn:
        hand = opening.hand.copy()
        hand[ix[turn]] = (int(hand[ix[turn]]) + 1) % 3
        opening = replace(opening, hand=hand)
    near = {u: [names.get(v) for v in opening.near[i]] for i, u in names.items()}
    wide = LAB["groups"](near, 7)
    groups = [LAB["groups"](near)[P], wide[R], wide[B]]
    enrolled = {F}.union(*groups)
    assert len(enrolled) == 1 + sum(map(len, groups))
    assert all(1 <= opening.stock[ix[u]] <= 4 for u in enrolled)

    def settle(reverse):
        bank = Settlement(opening)
        bank.advance(reverse=reverse)
        assert bank.settled
        books = {}
        for u in enrolled:
            i = ix[u]
            word = bank.words(i).tobytes()
            assert word and max(word) < 6
            books[u] = [near[u], [names.get(v) for v in opening.priority[i]], word.hex()]
        return books

    books = settle(False)
    assert books == settle(True)
    return dict(books=books, arms=list(map(sorted, groups)))


def check(record):
    rows = {}
    for radius in (68, 70, 72, 74):
        for collar in (3, 7):
            for turn in ((0, 63119, 63206) if radius == 70 else (0,)):
                key = f"{radius}/{collar}/{turn}"
                rows[key] = collect(radius, collar, turn)
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    file = HERE / "beats.json.xz"
    if record:
        with file.open("xb") as dst:
            dst.write(lzma.compress(raw))
    assert lzma.decompress(file.read_bytes()) == raw
    print(len(rows), "settled panels, both orders")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record only to create a missing archive.")
    check("--record" in sys.argv)
