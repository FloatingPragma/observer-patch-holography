"""Fresh complete openings for the comparison and the longer second device."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
S = run_path(str(HERE / "settle.py"))
A = S["A"]
LONG = (520, 273, 275, 524, 537, 542, 541)
SUPPLIES = (527, 522, 609, 560, 368, 284, 514, 261, 539, 516, 530)
BUYS = [(273, n) for n in range(8)] + [(h, 1) for h in LONG if h != 273]


def long_opening(a, mode, site, units):
    feeds = set(SUPPLIES)
    if mode == "traffic":
        feeds.remove(522)
    stock = a.active.astype(np.int32)
    for h in feeds:
        stock[h] += 936 - 311*sum(v in feeds for v in a.near[h])
    stock[site] += units
    stock[0] += int(a.stock.sum()-stock.sum())
    assert stock[0] >= 1 and stock.sum() == a.stock.sum() == 10200
    return replace(a, stock=stock)


def capture():
    assert A["VERSION"] == "level_indexed_repair/0.1"
    for seed in (8803, 64129):
        for flip in (False, True):
            a = A["prepare"](level=3, placement=1, seed=seed, stock=4, reverse_priority=flip)
            contacts = {u: [a.near[u].tolist(), a.priority[u].tolist()] for u in LONG+SUPPLIES}
            trials = {}
            for mode in ("short", "full", "traffic"):
                starts = ([(0, 0)] + [(h, 1) for h in S["CELLS"]]) if mode == "short" else BUYS
                for site, count in starts:
                    start = (S["opening"](a, "traffic", site) if mode == "short"
                             else long_opening(a, mode, site, count))
                    bank = A["Settlement"](start).advance()
                    other = A["Settlement"](start).advance(reverse=True)
                    assert bank.settled and other.settled
                    assert bank.fingerprint() == other.fingerprint()
                    words = {u: bytes(bank.words(u)[:2160]).hex() for u in contacts}
                    trials[f"{mode}/{site}/{count}"] = dict(words=words, digest=bank.fingerprint())
            print(seed, flip, len(trials), flush=True)
            yield dict(seed=seed, reverse=flip, contacts=contacts, trials=trials)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        sys.exit("Enable assertions. Use --record only for a new archive.")
    A["save"](HERE / "phase.json.gz", list(capture()), bool(sys.argv[1:]))
