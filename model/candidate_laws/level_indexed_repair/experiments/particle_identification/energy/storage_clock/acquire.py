"""Run the native bounded-202 capture, timed hold and independently paid reports."""

import argparse
import ctypes
from dataclasses import replace
from functools import cache
import gzip
import json
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[3]
sys.path.insert(0, str(LAW))
from continuation import advance_reserved, reserve  # noqa: E402
from engine import FIELDS, Settlement, View, native, prepare  # noqa: E402

CLOCK, REFERENCE, READER, TRAP, SOURCE = 0, 3, 5, 7, 18
RELAYS = (16, 29, 14)
# The source and reference each make complete ordinary turns; their unselected
# outputs end at withholding stations. The receiving trap itself clears freely.
AIM = {18: 7, 7: 0, 0: 5, 3: 0, 16: 29, 29: 14, 14: 5}


@cache
def opening(reverse):
    chart = prepare(
        level=202, placement=1, seed=1499, stock=1, reverse_priority=reverse
    )
    stock = np.zeros_like(chart.stock)
    stock[[SOURCE, REFERENCE, CLOCK, *RELAYS]] = 1
    hand = chart.hand.copy()
    for u, v in AIM.items():
        hand[u] = list(chart.near[u]).index(v)
    assert chart.bea == READER
    assert chart.near[TRAP, (int(hand[TRAP]) + 1) % 3] == RELAYS[0]
    assert chart.near[CLOCK, (int(hand[CLOCK]) + 1) % 3] == TRAP
    return Settlement(replace(chart, hand=hand, stock=stock)).advance()


def shoot(reverse, total, before, prompt, science, substitute=False):
    bank = reserve(
        opening(reverse),
        {REFERENCE: 3 * total, SOURCE: 4, CLOCK: 2, TRAP: int(substitute)},
    )
    view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))

    def pay(*stations):
        seq = np.asarray(stations, dtype=np.int32)
        if seq.size:
            status = native().mounted(
                ctypes.byref(view),
                bank.a.sink,
                bank.a.bea,
                bank.front.shape[1],
                seq.ctypes.data,
                len(seq),
            )
            if status:
                raise RuntimeError(f"Native payment failed ({status})")

    def give(u, units):
        if units:
            advance_reserved(bank, {u: units}, limit=0)

    def ticks(n):
        pay(*([REFERENCE] * (3 * n)))

    def report():
        give(CLOCK, 1)
        pay(CLOCK)

    give(REFERENCE, 3 * total)
    ticks(before)
    if science:
        source_dose = 1 if substitute else 4
        give(TRAP, int(substitute))
        give(SOURCE, source_dose)
        pay(*([SOURCE] * source_dose))
        pay(TRAP)
    assert int(bank.stock[TRAP]) == int(science)
    if prompt:
        report()
    ticks(total - before)
    assert int(bank.stock[TRAP]) == int(science)
    if not prompt:
        report()
    report()
    if bank.stock[TRAP] > 1:
        pay(TRAP, *RELAYS)
    # The stop reading is taken at receipt of the task. The reader and the
    # unused doors can hold further work outside this measurement.
    changed = list(map(int, np.flatnonzero(bank.credit + bank.debit)))
    books = {str(u): bank.words(u).tobytes().hex() for u in changed}
    exterior = {str(u): list(bank.journal(u)) for u in changed if u != CLOCK}
    assert int(bank.credit[READER]) == 1 + bool(science)
    return dict(
        total=total,
        before=before,
        prompt=prompt,
        science=science,
        substitute=substitute,
        books=books,
        grants=[
            [int(u), int(version), list(amounts)]
            for (u, version), amounts in bank.funding_log.items()
        ],
        exterior=exterior,
    )


def acquire():
    panels = []
    for reverse in (False, True):
        shots = [
            shoot(reverse, total, before, prompt, True)
            for total in (0, 8, 13)
            for before in range(total + 1)
            for prompt in (False, True)
        ]
        shots.extend(
            shoot(reverse, 8, before, prompt, False)
            for before in (0, 4, 8)
            for prompt in (False, True)
        )
        shots.extend(
            shoot(reverse, 13, 4, prompt, True, True) for prompt in (False, True)
        )
        ids = sorted({int(u) for shot in shots for u in shot["books"]})
        bank = opening(reverse)
        roster = {
            str(u): dict(
                doors=bank.near[u].tolist(),
                priority=bank.priority[u].tolist(),
                opening=int(bank.stock[u]),
                hand=int(bank.hand[u]),
            )
            for u in ids
        }
        panels.append(dict(reverse=reverse, roster=roster, shots=shots))
    return panels


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    raw = json.dumps(acquire(), separators=(",", ":"), sort_keys=True).encode()
    archive = HERE / "books.json.gz"
    if args.record:
        archive.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print("All 112 native storage-clock exposures reproduced.")
