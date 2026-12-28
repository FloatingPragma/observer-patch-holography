"""Collect three independently shuttered native payments and a bracketed receiver book."""

import argparse
from collections import Counter
import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[2]
sys.path.insert(0, str(LAW))
from continuation import advance_reserved, reserve  # noqa: E402 — load the repository-local implementation.
from engine import FIELDS, Settlement, View, native  # noqa: E402 — load the repository-local implementation.
from opening import prepare  # noqa: E402 — load the repository-local implementation.

MIXER, RECEIVER, START, STOP = 0, 11, 14, 18
SOURCES = (3, 11, 5)
DOSES = ("", "R", "E", "T", "RE", "RT", "ET", "RET", "direct")
SETTINGS = ("through", "left", "right", "alternate")


def opening(setting, priority, direct):
    base = prepare(0, stock=1, reverse_priority=priority == "descending")
    hand = base.hand.copy()
    assert tuple(base.near[MIXER]) == SOURCES
    for index, source in enumerate(SOURCES):
        toward = base.near[source].tolist().index(MIXER)
        bypass = {"through": 0, "left": 1, "right": 2, "alternate": 1 + index % 2}
        hand[source] = (toward + bypass[setting]) % 3
    for marker in (START, STOP):
        hand[marker] = base.near[marker].tolist().index(RECEIVER)
    hand[MIXER] = 1 if direct else 0
    return Settlement(replace(base, hand=hand, mask=np.zeros_like(base.mask))).advance()


def exposure(cold, dose, order, roster):
    grants = Counter({MIXER: 1, START: 1, STOP: 1})
    grants.update(s for label, s in zip("RET", SOURCES) if label in dose)
    bank = reserve(cold, grants)
    view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))

    def offer(station, *, inject=False, required=False):
        if inject:
            advance_reserved(bank, {station: 1}, limit=0)
        addr = ctypes.c_int32(station)
        code = native().mounted(
            ctypes.byref(view), bank.a.sink, bank.a.bea, bank.front.shape[1],
            ctypes.byref(addr), 1,
        )
        assert code == 0 or (code == 8 and not required), (station, code)

    sources = list(zip("RET", SOURCES))
    for label, source in sources if order == "forward" else reversed(sources):
        offer(source, inject=label in dose, required=label in dose)
    for _ in SOURCES:
        offer(MIXER)
    for station in (START, MIXER, STOP):
        offer(station, inject=True, required=True)
    assert not bank.remaining
    books = {}
    for u in map(int, np.flatnonzero(bank.credit + bank.debit)):
        books[str(u)] = bank.words(u).tobytes().hex()
        roster[str(u)] = [bank.near[u].tolist(), bank.priority[u].tolist()]
    return books


def collect():
    data = {}
    for priority in ("ascending", "descending"):
        roster, trials = {}, {}
        for setting in SETTINGS:
            for direct in (False, True):
                cold = opening(setting, priority, direct)
                for order in ("forward", "reverse"):
                    for dose in (("direct",) if direct else DOSES[:-1]):
                        key = "/".join((setting, order, dose or "blank"))
                        trials[key] = exposure(cold, dose, order, roster)
        data[priority] = dict(roster=roster, trials=trials)
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(collect(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        with path.open("xb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("144 complete Level 0 receiver books reproduced")
