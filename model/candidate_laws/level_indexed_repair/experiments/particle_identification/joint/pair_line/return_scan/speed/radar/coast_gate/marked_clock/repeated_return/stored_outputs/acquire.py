"""Store actual optical outputs locally, stop the source, and open the receivers."""

from collections import Counter
import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
J, X, B, C, D, R = (A[k] for k in ("J", "X", "B", "C", "D", "R"))
BANKS = (B, D, R)
N = 4096
fork = A["GATE"]["FORK"]
native = A["NATIVE"]


def view(bank):
    return native["View"](
        *(getattr(bank, name).ctypes.data for name in native["FIELDS"])
    )


def local(bank, ids, stations):
    return {
        str(u): [
            int(bank.stock[i]),
            int(bank.hand[i]),
            int(bank.debit[i]),
            int(bank.credit[i]),
        ]
        for u in stations
        if (i := ids[u]) >= 0
    }


def pages(bank, cuts, ids, stations):
    return {
        str(u): bank.words(ids[u])[cuts[ids[u]] :].tobytes().hex()
        for u in stations
        if bank.debit[ids[u]] + bank.credit[ids[u]] != cuts[ids[u]]
    }


def park(bank, site, count=1):
    assert bank.stock[site] >= count
    bank.stock[site] -= count
    bank.stock[bank.a.sink] += count


def reserve(original, ids, stations):
    bank = fork(original)
    start = bank.debit + bank.credit
    room = start + 32
    for u in stations:
        room[ids[u]] += 16 * N
    bank.start = np.r_[np.int64(0), np.cumsum(room)]
    bank.tape = np.zeros(int(bank.start[-1]), dtype=np.uint8)
    for i in np.flatnonzero(start):
        bank.tape[bank.start[i] : bank.start[i] + start[i]] = original.words(i)
    return bank


def exposure(original, ids, names, stations, mode, cycles=N):
    bank = reserve(original, ids, stations)
    start = bank.debit + bank.credit
    for u in BANKS:
        assert bank.stock[ids[u]] == 1
        park(bank, ids[u])
    first = local(bank, ids, stations)
    ctl = view(bank)
    pay = native["native"]().mounted
    actions = {u: np.array([ids[u]], dtype=np.int32) for u in (J, X)}
    b_ordinal = int(bank.credit[ids[B]])
    kept, parked = Counter(), Counter()
    clock_slot = 1 if mode == "shift" else 2
    for _ in range(8 * cycles):
        bank.stock[ids[J]] += 1
        payer = J
        while payer in actions and bank.stock[ids[payer]] > 1:
            i = ids[payer]
            dest = int(bank.near[i, bank.hand[i]])
            error = pay(
                ctypes.byref(ctl),
                bank.a.sink,
                bank.a.bea,
                bank.front.shape[1],
                actions[payer].ctypes.data,
                1,
            )
            if error:
                raise RuntimeError(f"Native optical payment error {error}")
            receiver = names[dest]
            if receiver in (B, C, D, R):
                preserve = (
                    receiver == R
                    or (receiver == D and mode != "blind")
                    or (
                        receiver == B
                        and (bank.credit[dest] - b_ordinal) % 3 == clock_slot
                    )
                )
                if preserve:
                    kept[receiver] += 1
                else:
                    park(bank, dest)
                    parked[receiver] += 1
            payer = receiver
    changed = set(np.flatnonzero(bank.debit + bank.credit != start))
    assert changed <= {ids[u] for u in (J, X, B, C, D, R)}
    for u in (J, X):
        assert (bank.stock[ids[u]], bank.hand[ids[u]]) == (
            original.stock[ids[u]],
            original.hand[ids[u]],
        )
    assert bank.stock.sum() == original.stock.sum() + 8 * cycles
    assert bank.stock[bank.a.sink] == original.stock[original.a.sink] + 3 + sum(
        parked.values()
    )
    assert all(bank.stock[ids[u]] == kept[u] for u in BANKS)
    row = dict(
        first=first,
        charged=local(bank, ids, stations),
        pages=pages(bank, start, ids, stations),
        held=dict(kept),
        retired=dict(parked),
        grants=8 * cycles,
    )
    return bank, row


def discharge(funded, ids, names, stations, top_up=0, keep_from=None):
    bank = reserve(funded, ids, stations)
    bank.stock[ids[D]] += top_up
    if keep_from is not None:
        assert keep_from in (0, D, R) and bank.stock[ids[X]] == 1
        park(bank, ids[X])
    start = bank.debit + bank.credit
    lane = int(bank.progress[0] % 2)
    selected, seen = None, 0
    before = local(bank, ids, stations)
    exits = sorted({int(v) for u in BANKS for v in bank.near[ids[u]]})
    assert not set(exits) & {ids[u] for u in BANKS}
    x_slot = exits.index(ids[X])
    assert bank.a.sink not in exits
    ctl = view(bank)
    advance = native["native"]().advance
    bank.progress[1] = 0
    while not bank.settled:
        earlier = bank.credit[exits].copy()
        error = advance(
            ctypes.byref(ctl), bank.a.sink, bank.a.bea, bank.front.shape[1], 0, 1
        )
        if error:
            raise RuntimeError(f"Native ordinary discharge error {error}")
        deposited = bank.credit[exits] - earlier
        assert (bank.stock[exits] >= deposited).all()
        if keep_from in (D, R) and deposited[x_slot]:
            count = int(deposited[x_slot])
            for slot, word in enumerate(bank.words(ids[X])[-count:], 1):
                inlet = int(word) % 8 - 3
                assert 0 <= inlet < 3
                if names[int(bank.priority[ids[X], inlet])] == keep_from:
                    seen += 1
                    if seen == 683:
                        assert selected is None
                        selected = [keep_from, int(earlier[x_slot]) + slot]
                        deposited[x_slot] -= 1
        bank.stock[exits] -= deposited
        bank.stock[bank.a.sink] += deposited.sum()
    assert bank.stock.sum() == funded.stock.sum() + top_up
    assert all(
        int(i) in {ids[u] for u in BANKS}
        for i in np.flatnonzero(bank.debit != funded.debit)
    )
    retired = {str(names[i]): int(bank.credit[i] - funded.credit[i]) for i in exits}
    if keep_from in (D, R):
        assert seen == 1365 and selected is not None
        retired[str(X)] -= 1
    assert bank.stock[bank.a.sink] - funded.stock[funded.a.sink] == sum(
        retired.values()
    ) + (keep_from is not None)
    return bank, dict(
        top_up=top_up,
        lane=lane,
        closing_lane=int(bank.progress[0] % 2),
        keep_from=keep_from,
        selected=selected,
        before=before,
        after=local(bank, ids, stations),
        retired=retired,
        pages=pages(bank, start, ids, stations),
    )


def price(bank, original, ids, names):
    stock = int(bank.stock[ids[D]])
    x_stock = int(bank.stock[ids[X]])
    assert (
        stock in (0, 1)
        and x_stock in (0, 1)
        and np.array_equal(bank.hand, original.hand)
    )
    target = original.stock[:-1].copy()
    target[ids[D]] = stock
    target[ids[X]] = x_stock
    assert np.array_equal(bank.stock[:-1], target)
    meter = A["ASSAY"]["meter"]
    standard = fork(original)
    # Provide tape room at all working instruments.
    standard = A["copy_bank"](standard, ids)
    meter(standard, ids, names, (1, 1))
    bids = {}
    for pair in A["TRAP"]["menus"](stock, x_stock):
        cp = fork(bank)
        words = meter(cp, ids, names, pair)
        restored = (
            np.array_equal(cp.hand, standard.hand)
            and np.array_equal(cp.stock[:-1], standard.stock[:-1])
            and cp.progress[0] % 2 == standard.progress[0] % 2
        )
        bids[f"{pair[0]}/{pair[1]}"] = dict(words=words, restored=bool(restored))
    return bids


def take(width, sense):
    original, ids, launch = A["TRAP"]["mounted"](width, sense, "flight", X)
    names = {i: u for u, i in ids.items()}
    stations = sorted(
        {J, X, B, C, D, R}
        | {names[int(v)] for u in BANKS for v in original.near[ids[u]]}
    )
    charts = {
        str(u): [
            [names.get(int(i)) for i in array[ids[u]]]
            for array in (original.near, original.priority)
        ]
        for u in stations
    }
    rows = {}
    for mode, cycles in (("open", N), ("blind", N), ("shift", N), ("source_off", 0)):
        bank, row = exposure(original, ids, names, stations, mode, cycles)
        trials = {}
        for amount in (0, N - 1, N, N + 1) if mode == "blind" else (0,):
            cp, panel = discharge(bank, ids, names, stations, amount)
            if mode != "source_off" and amount in (0, N):
                panel["price"] = price(cp, original, ids, names)
            trials[str(amount)] = panel
        rows[mode] = dict(exposure=row, trials=trials)
        if mode == "open":
            target_trials = {}
            for keep_from in (0, D, R):
                cp, panel = discharge(bank, ids, names, stations, keep_from=keep_from)
                panel["price"] = price(cp, original, ids, names)
                target_trials[str(keep_from)] = panel
            rows[mode]["target_trials"] = target_trials
    return dict(launch=launch, charts=charts, rows=rows)


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    data = {}
    for sense in (1, -1):
        a, b = (take(w, sense) for w in (3, 4))
        # The outer collector has one unvisited contact beyond the smaller mounting.
        assert a["rows"] == b["rows"] and a["launch"] == b["launch"]
        assert {u for u in a["charts"] if a["charts"][u] != b["charts"][u]} == {
            "32670742"
        }
        a["wide_charts"] = b["charts"]
        data[str(sense)] = a
        print(
            f"Both work collars, sense {sense}, 4096 returns and independent receiver discharges.",
            flush=True,
        )
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dst = HERE / "books.json.gz"
    if sys.argv[1:] and not dst.exists():
        with dst.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dst.read_bytes()) == raw
