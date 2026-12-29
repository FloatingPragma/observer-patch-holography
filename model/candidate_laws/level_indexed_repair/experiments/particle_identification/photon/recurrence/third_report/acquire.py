"""Price the third signed-clock handoff and date it with an independent arrival."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "acquire.py"))
SERVICE = BASE["SERVICE"]
PAY = run_path(str(HERE.parents[2] / "propagation/ordinary_front/work/acquire.py"))[
    "pay"
]
S, C, H, OUT = 1357, 1712, 1719, 1714
G = 1765
PILOT = (*BASE["PILOT"][:-1], 1791, 1784, 1763, 1716, H)
LENGTHS = (16, 18, 20, 24, 40, 46, 48, 50, 52)


def shot(width, side, length, reverse, signal):
    mesh, loc, near = SERVICE["mounted"](width, "primary", 42, H, C)
    stock, hand, priority = mesh.stock.copy(), mesh.hand.copy(), mesh.priority.copy()
    stock[loc[G]] = stock[loc[1674]] = 0
    for u, step in ((1714, 2), (1719, 1)):
        hand[loc[u]] = (hand[loc[u]] + step) % 3
    hand[loc[S]] = side
    hand[loc[G]] = near[G].index(1674)
    for u, v in zip(PILOT, PILOT[1:]):
        hand[loc[u]] = near[u].index(v)
    if reverse:
        priority[loc[H]] = priority[loc[H], ::-1].copy()
    if length:
        stock[loc[PILOT[-length - 1]]] += 1
    stock[loc[S]] += signal
    bank = BASE["Settlement"](replace(mesh, stock=stock, hand=hand, priority=priority))
    names = {i: u for u, i in loc.items()}
    names[mesh.sink] = names[-1] = None
    words = {}
    prices = {}

    def task():
        offers = []
        for g in (0, 1):
            extra = [loc[H]] * g
            trial = SERVICE["reserve"](bank, extra)
            SERVICE["advance_reserved"](trial, extra, limit=0)
            event = PAY(trial, loc[H])
            if event is not None:
                event[:2] = [int(i) for i in event[:2]]
            offers.append(event)
        return offers

    labels = bank.credit
    for visit in range(80):
        if bank.settled:
            break
        old = bank.credit + bank.debit
        c, h, n_port = int(labels[loc[C]]), int(labels[loc[H]]), len(words.get(H, []))
        bank.advance(limit=1)
        end = bank.credit + bank.debit
        for i in np.flatnonzero(end != old):
            u = names[i]
            words.setdefault(u, []).append(
                [visit, bank.words(i)[old[i] :].tobytes().hex()]
            )
        if signal and length in (0, 52):
            if c < 3 == labels[loc[C]]:
                prices["before"] = task()
            if c == 3 and h < labels[loc[H]] and int(labels[loc[H]]) == 2:
                prices["after"] = task()
        if n_port < len(words.get(H, [])):
            new = bytes.fromhex(words[H][-1][1])
            pilot_word = 3 + list(priority[loc[H]]).index(loc[1716])
            if length and pilot_word in new:
                prices["pilot"] = task()
                break
    else:
        raise AssertionError("missing end of measurement")
    if not length:
        assert bank.settled
    charts = {
        str(u): [list(near[u]), [names.get(i) for i in priority[loc[u]]]] for u in words
    }
    return {
        "books": words,
        "chart": charts,
        "reports": bank.front[1, : bank.credit[loc[H]]].tolist(),
        "bids": prices,
    }


def take(width):
    rows = {}
    for side in (0, 1):
        for signal in (0, 1):
            for length in (0, *LENGTHS) if signal else (0, 24, 40, 52):
                for priority in (0, 1):
                    case = (side, length, priority, signal)
                    rows["/".join(map(str, case))] = shot(width, *case)
    return rows


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")

    def pack(width):
        return json.dumps(take(width), sort_keys=True, separators=(",", ":")).encode()

    raw = pack(12)
    assert pack(13) == raw
    p = HERE / "books.json.gz"
    if sys.argv[1:] and not p.exists():
        with p.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(p.read_bytes()) == raw
