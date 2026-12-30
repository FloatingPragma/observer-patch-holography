"""Price the remote collision and hold a ready third job for one ordinary visit."""

from collections import Counter
import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
EXP = run_path(str(HERE.parent / "acquire.py"))
RIG, BASE = EXP["RIG"], EXP["BASE"]
METER = run_path(str(HERE.parents[1] / "half_rate/subclock/work_ticks/acquire.py"))
KERNEL = METER["TOOLS"]
from continuation import reserve
STATIONS = RIG["STATIONS"]
CUTS = ("pass", "park", "clock_release", "early", "one", "loan")


def name(bank, i):
    return 2 * int(bank.a.names[i // 2]) + int(i % 2)


def prefix(bank, roster):
    return {str(v): bank.words(i).tobytes().hex() for v, i in roster.items()}


def mounted(bank, sequence):
    if not len(sequence):
        return
    script = np.asarray(sequence, dtype=np.int32)
    view = KERNEL["View"](*(getattr(bank, k).ctypes.data for k in KERNEL["FIELDS"]))
    assert KERNEL["native"]().mounted(ctypes.byref(view), bank.a.sink, bank.a.bea,
                                      bank.front.shape[1], script.ctypes.data, len(script)) == 0


def ordinary_half(bank, parity, cap, at):
    # Baseline priorities at these two mounted windows are ascending sender ID.
    # All eligible senders are in the same lane. Incoming grants cannot
    # fund another eligible sender during the roster of this half-visit.
    senders = np.arange(parity, bank.a.sink, 2)
    counts = np.clip(bank.stock[senders]-1, 0, 3)
    wanted = int(counts[at//2]) if at % 2 == parity else 0
    if cap is not None:
        assert at % 2 == parity
        counts[at//2] = min(wanted, cap)
    mounted(bank, np.repeat(senders, counts))
    return wanted


def campaign(reverse, delay, arm):
    names, _, contacts = RIG["layout"](202)
    bank, coords, _ = EXP["WIDE"](44, reverse)
    roster = {v: coords[p] for p, v in names.items()}
    uids = [coords[p] for p in STATIONS]
    middle = uids[1]
    neighbours = {str(v): [name(bank, i) for i in bank.near[k]] for v, k in roster.items()}
    priority = {str(v): [name(bank, i) for i in bank.priority[k]] for v, k in roster.items()}
    good = bank.priority.copy()
    good[good < 0] = bank.a.sink + 1
    # -1 placeholders at artificial/true drains can sort last; positive
    # payers must appear in ascending order wherever more than one can issue.
    assert all(np.all(row[row < bank.a.sink][:-1] <= row[row < bank.a.sink][1:]) for row in good)
    ids = [names[p] for p in STATIONS]
    clocks = [names[contacts(p)[2]] for p in STATIONS]
    slots = [3 + priority[str(u)].index(v) for u, v in zip(ids, clocks)]
    original = json.loads(gzip.decompress((HERE.parent / "wider.json.gz").read_bytes()))[
        f"202/44/{int(reverse)}/{int(delay)}"][arm]
    c, motor = coords[RIG["CENTRE"]], coords[contacts(RIG["CENTRE"])[1]]
    src_clock = 3 + bank.priority[c].tolist().index(motor)
    if delay:
        while src_clock not in bank.words(c):
            bank.advance(limit=1, reverse=reverse)
    early = []
    for phase in RIG["ARMS"][arm]:
        path = RIG["PATHS"][phase]
        for a in path[:-1]:
            early.append(BASE["PAY"](bank, coords[a]))
    assert early == original["early"]
    starts = [int(bank.a.stock[u]) for u in uids]
    openings = [int(bank.a.hand[u]) for u in uids]
    phase = int(bank.progress[0]) % 2
    panels = {}
    for mode in CUTS:
        b = KERNEL["fork"](bank)
        ticks = [int(np.count_nonzero(b.words(u) == slot)) for u, slot in zip(uids, slots)]
        lane = phase
        marker = None
        mark = 3 + int(delay) if mode == "early" else 4 + int(delay)
        prices = {}
        gate = None
        held = False
        layers = [[int(bank.progress[0]), *[len(b.words(u)) for u in uids]]]
        for _ in range(60):
            before = [len(b.words(u)) for u in uids]
            if marker is not None:
                assert lane == middle % 2
                paid_at = len(b.words(middle))
                if mode == "loan":
                    mounted(b, [-middle-1, 1])
                limit = {"pass": 3, "park": 2, "clock_release": 2, "early": 2, "one": 1, "loan": 3}[mode]
                available = ordinary_half(b, lane, limit, middle)
                gate = dict(cut=paid_at, available=available, limit=limit,
                            funded=int(mode == "loan"), wave=marker,
                            after=len(b.words(middle)))
                held = mode == "clock_release" and available > limit
                marker = None
            else:
                limit = max(0, int(b.stock[middle])-2) if held and lane == middle % 2 else None
                ordinary_half(b, lane, limit, middle)
            lane = 1-lane
            layers.append([layers[-1][0]+1, *[len(b.words(u)) for u in uids]])
            for j, (u, slot, physical) in enumerate(zip(uids, slots, ids)):
                burst = b.words(u)[before[j]:]
                count = int(np.count_nonzero(burst == slot))
                if count:
                    assert count == 1 and all(int(op) < 6 and int(op) >= 3 for op in burst)
                    ticks[j] += 1
                    if held and j == 1:
                        gate["release"] = [ticks[j], len(b.words(u))]
                        held = False
                    if mode == "pass" and ticks[j] in (1+2*j+delay, 2+2*j+delay, 3+2*j+delay):
                        cut = len(b.words(u))
                        prices[f"{physical}/{ticks[j]}"] = dict(cut=cut, jobs=METER["buy"](b, u))
                    if j == 1 and ticks[j] == mark:
                        marker = "".join(map(str, map(int, burst)))
            if min(ticks) >= 10 and all(len(b.words(u)) > 0 and b.words(u)[-1] < 3 for u in uids):
                break
        assert min(ticks) >= 10 and gate is not None and not held
        pages = prefix(b, roster)
        if mode == "pass":
            assert all(original["books"][v].startswith(tape) for v,tape in pages.items())
        panels[mode] = dict(books=pages, gate=gate, prices=prices, layers=layers)
        if mode in ("pass", "clock_release"):
            # The finite prefix used only legal payments with the original
            # funding. Resume unrestricted service in the full-size journal.
            end = reserve(b, {}).advance(reverse=reverse)
            assert end.settled
            endbooks = prefix(end, roster)
            assert end.sent.sum() == original["total"]
            for v, recorded in original["books"].items():
                assert Counter(bytes.fromhex(recorded)) == Counter(bytes.fromhex(endbooks[v]))
            panels[mode]["at_clearance"] = {
                "payments": int(end.sent.sum()), "books": endbooks,
            }
    return dict(panels=panels, near=neighbours, priority=priority, ids=ids, clocks=clocks,
                stock=starts, hands=openings, early=early)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    outcomes = {}
    for reverse in (0, 1):
        for delay in (0, 1):
            for arm in ("blank", "both"):
                key = f"{reverse}/{delay}/{arm}"
                outcomes[key] = campaign(reverse, delay, arm)
                print(key, flush=True)
    path = HERE / "receipts.json.gz"
    raw = json.dumps(outcomes, sort_keys=True, separators=(",", ":")).encode()
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
