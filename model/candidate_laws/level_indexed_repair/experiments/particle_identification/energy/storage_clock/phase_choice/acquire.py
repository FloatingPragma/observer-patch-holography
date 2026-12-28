"""Reopen the archived storage cuts and read two ordinary paid doors."""

import argparse
import ctypes
import gzip
import json
from pathlib import Path
import runpy

import numpy as np

HERE = Path(__file__).resolve().parent
PARENT = HERE.parent
lab = runpy.run_path(str(PARENT / "acquire.py"))
READER, CARRY = 5, 12
TOTAL_PULSES = 40


def payments(bank):
    view = lab["View"](*(getattr(bank, f).ctypes.data for f in lab["FIELDS"]))

    def pay(u):
        station = ctypes.c_int32(u)
        error = lab["native"]().mounted(
            ctypes.byref(view), bank.a.sink, bank.a.bea, bank.front.shape[1],
            ctypes.byref(station), 1,
        )
        if error:
            raise ValueError(f"Station {u} could not pay ({error})")
        return int(bank.words(u)[-1]) & 7

    return pay


def reopen(panel, shot):
    """Replay a legal extension of the archived paired local orders."""
    grants = {(u, i): amounts for u, i, amounts in shot["grants"]}
    budget = {}
    for (u, _), amounts in grants.items():
        budget[u] = budget.get(u, 0) + sum(amounts)
    bank = lab["reserve"](lab["opening"](panel["reverse"]), budget)
    pay = payments(bank)
    words = {int(u): bytes.fromhex(s) for u, s in shot["books"].items()}
    cut = {u: 0 for u in words}
    while any(cut[u] < len(w) for u, w in words.items()):
        count = 0
        for u, tape in words.items():
            i = cut[u]
            if i == len(tape) or tape[i] & 7 >= 3:
                continue
            side = tape[i] & 7
            v = panel["roster"][str(u)]["doors"][side]
            j = cut[v]
            peer = panel["roster"][str(v)]["priority"].index(u)
            if j == len(words[v]) or words[v][j] & 7 != 3 + peer:
                continue
            for site, version in ((u, i), (v, j)):
                for amount in grants.pop((site, version), []):
                    lab["advance_reserved"](bank, {site: amount}, limit=0)
            assert pay(u) == side
            cut[u] += 1
            cut[v] += 1
            count += 1
        if not count:
            raise ValueError("The paired orders could not be replayed")
    assert not grants
    assert all(bank.words(u).tobytes() == w for u, w in words.items())
    assert all(list(bank.journal(int(u))) == book for u, book in shot["exterior"].items())
    return bank


def readout(parent, setting):
    # Mode selection and both admissions follow the closing scientific report.
    stamps = [e["latestForeignCredit"] for e in parent.journal(READER) if e["kind"] == "credit"]
    if len(stamps) == 1:
        return dict(stamps=stamps, suffix={}, sample=None)
    assert len(stamps) == 2
    pulses = setting * (stamps[1] - stamps[0])
    assert 0 <= pulses < TOTAL_PULSES
    grant = {READER: TOTAL_PULSES + 2, CARRY: 1}
    bank = lab["reserve"](parent, grant)
    lab["advance_reserved"](bank, grant, limit=0)
    pay = payments(bank)
    assert bank.near[READER, pay(READER)] == CARRY
    for i in range(TOTAL_PULSES):
        if i == pulses:
            # Read the carry before the sample issue at 5 can advance it.
            high = pay(CARRY)
        low = pay(READER)
        if i == pulses:
            sample = [low, high]
        if bank.near[READER, low] == CARRY:
            pay(CARRY)
    changed = np.flatnonzero(bank.debit + bank.credit > parent.debit + parent.credit)
    return dict(
        stamps=stamps,
        sample=sample,
        suffix={
            str(u): bank.words(u)[parent.debit[u] + parent.credit[u]:].tobytes().hex()
            for u in changed
        },
    )


def acquire():
    parents = json.loads(gzip.decompress((PARENT / "books.json.gz").read_bytes()))
    result = []
    for panel in parents:
        cases = []
        for i, shot in enumerate(panel["shots"]):
            if shot["total"] != 13 and not (not shot["science"] and shot["before"] == 4):
                continue
            bank = reopen(panel, shot)
            for setting in (1, 3):
                cases.append(dict(parent=i, setting=setting, **readout(bank, setting)))
        sites = sorted({int(u) for case in cases for u in case["suffix"]})
        b = lab["opening"](panel["reverse"])
        result.append(dict(
            reverse=panel["reverse"],
            roster={str(u): dict(doors=b.near[u].tolist(), priority=b.priority[u].tolist(),
                                 stock=int(b.stock[u]), hand=int(b.hand[u])) for u in sites},
            cases=cases,
        ))
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(acquire(), sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Reproduced both post-delivery settings at both receiving priorities.")
