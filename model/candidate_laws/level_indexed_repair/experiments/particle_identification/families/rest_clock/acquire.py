"""Acquire rest-contact trials and their timed source-sensitive reset controls."""

from dataclasses import replace
import ctypes
from functools import cache
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
prior = runpy.run_path(
    str(HERE.parents[1] / "energy/storage_clock/contact_probe/acquire.py")
)
lab = prior["lab"]
TOTAL = 17


@cache
def opening(reverse, source_bit, reset_bit):
    mesh = prior["opening"](reverse, False).a
    mask = mesh.mask.copy()
    mask[18] = source_bit
    mask[16] = reset_bit
    return lab["Settlement"](replace(mesh, mask=mask)).advance()


def shoot(reverse, source_bit, mode, wait):
    reset_bit = 0 if mode.startswith("sham") else 4
    bank = lab["reserve"](
        opening(reverse, source_bit, reset_bit), {18: 4, 5: 1, 16: 1, 3: 6 * TOTAL}
    )
    for u, n in [(18, 4), (5, 1), (16, 1), (3, 6 * TOTAL)]:
        lab["advance_reserved"](bank, {u: n}, limit=0)
    view = lab["View"](*(getattr(bank, f).ctypes.data for f in lab["FIELDS"]))

    def pay(*payers):
        batch = np.asarray(payers, dtype=np.int32)
        code = lab["native"]().mounted(
            ctypes.byref(view),
            bank.a.sink,
            bank.a.bea,
            bank.front.shape[1],
            batch.ctypes.data,
            len(batch),
        )
        assert code == 0

    if wait < TOTAL:
        pay(*([3] * (3 * (TOTAL - wait))))
    pay(18, 18, 18, 18, 7)
    assert bank.stock[7] == 1
    for tick in range(TOTAL + 1):
        if tick:
            pay(3, 3, 3)
        if mode.startswith(("reset", "sham")) and tick == int(mode.split("-")[1]):
            pay(16)
        if tick == wait:
            if mode == "direct-first":
                pay(16)
            pay(5, 0)
            if mode == "fixed":
                pay(16)
    if wait:
        pay(*([3] * (3 * wait)))
    assert bank.stock[7] == 3 and bank.debit[7] == 1
    pay(7)
    return dict(
        books={
            str(u): bank.words(u).tobytes().hex()
            for u in np.flatnonzero(bank.credit + bank.debit)
        },
        originals={str(u): [int(x) for x in bank.page[u]] for u in (7, 16)},
        carried={str(u): bank.known[u].tolist() for u in (7, 16)},
    )


def run():
    panels = []
    for reverse in (False, True):
        cases = {}
        for bit in (1, 8):
            for mode in (
                "fixed",
                "direct-first",
                "reset-4",
                "reset-9",
                "sham-4",
                "sham-9",
            ):
                cases[f"{bit}/{mode}"] = [
                    shoot(reverse, bit, mode, w) for w in range(TOTAL + 1)
                ]
        mesh = opening(reverse, 1, 4).a
        names = {
            int(u) for trials in cases.values() for row in trials for u in row["books"]
        }
        roster = {
            str(u): [
                mesh.near[u].tolist(),
                mesh.priority[u].tolist(),
                int(mesh.hand[u]),
                int(mesh.stock[u]),
            ]
            for u in names
        }
        panels.append(dict(cases=cases, roster=roster))
    return panels


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record saves the acquisition.")
    raw = json.dumps(run(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:]:
        with path.open("wb") as stream:
            stream.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("432 native holds and their funded readouts reproduced.")
