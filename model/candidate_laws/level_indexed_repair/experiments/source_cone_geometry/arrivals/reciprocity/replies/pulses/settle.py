"""Two powered devices on a complete opening. Nothing is mounted after release."""

from dataclasses import replace
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
CELLS = (520, 273, 524, 275, 537)
FEEDS = (527, 522, 609, 560, 542, 541, 368, 284, 514)


def opening(a, mode, extra):
    stock = a.active.astype(np.int32)
    stock[list(FEEDS[:6])] += 721
    stock[list(FEEDS[6:])] += 1080
    if mode == "traffic":
        stock[527], stock[522] = 1081, 1
    if mode == "loss":
        stock[368] = 1
    if extra:
        stock[extra] += 1
    stock[0] += int(a.stock.sum()-stock.sum())
    assert stock[0] >= 1 and stock.sum() == a.stock.sum() == 10200
    return replace(a, stock=stock)


def capture():
    assert A["VERSION"] == "level_indexed_repair/0.1"
    for seed in (1477, 31091):
        for flip in (False, True):
            a = A["prepare"](level=3, placement=1, seed=seed, stock=4, reverse_priority=flip)
            sites = CELLS + FEEDS
            contacts = {u: [a.near[u].tolist(), a.priority[u].tolist()] for u in sites}
            trials = {}
            for mode in ("full", "traffic", "loss"):
                for extra in ((0,) if mode == "loss" else (0, *CELLS)):
                    start = opening(a, mode, extra)
                    bank = A["Settlement"](start).advance()
                    other = A["Settlement"](start).advance(reverse=True)
                    assert bank.settled and other.settled
                    assert bank.fingerprint() == other.fingerprint()
                    words = {u: bytes(bank.words(u)[:2160]).hex() for u in sites}
                    trials[f"{mode}/{extra}"] = dict(words=words, digest=bank.fingerprint())
            print(seed, flip, len(trials), flush=True)
            yield dict(seed=seed, reverse=flip, contacts=contacts, trials=trials)


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        sys.exit("Enable assertions. Use --record only for a new archive.")
    A["save"](HERE / "pulses.json.gz", list(capture()), bool(sys.argv[1:]))
