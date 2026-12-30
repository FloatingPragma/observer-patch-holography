"""Purchase the fixed orbit basket at a clock intake on an independent native copy."""
import ctypes
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
MODE = run_path(str(HERE.parent / "half_rate/acquire.py"))
A = MODE["LABFILE"]
KERNEL = run_path(str(MODE["LAW"] / "experiments/particle_identification/energy/rest_pair/optical_x/common_radar/acquire.py"))


def basket(parent, order, roster, bonus, repeated):
    bank = KERNEL["fork"](parent)
    view = KERNEL["View"](*(getattr(bank, k).ctypes.data for k in KERNEL["FIELDS"]))

    def act(*ops):
        batch = np.asarray(ops, dtype=np.int32)
        return KERNEL["native"]().mounted(ctypes.byref(view), bank.a.sink, bank.a.bea,
                                          bank.front.shape[1], batch.ctypes.data, len(batch))

    if bonus:
        assert act(-order[0] - 1, 1) == 0
    def turn(require_bids):
        used = bank.credit + bank.debit
        bids = []
        for u in order:
            refusals = []
            for _ in range(12):
                status = act(u)
                refusals.append(status)
                if status:
                    assert status == 8 and act(-u - 1, 1) == 0 and act(u) == 0
            assert any(refusals) or not require_bids
            bids.append([int(s == 8) for s in refusals])
        after = bank.credit + bank.debit
        books = {str(v): bank.words(u)[used[u]:].tobytes().hex() for v, u in roster.items() if after[u] != used[u]}
        assert sum(len(bytes.fromhex(w)) for w in books.values()) == 2 * 84
        return dict(bids=bids, books=books)

    jobs = turn(True)
    if repeated is not None:
        resident = bank.stock[order].copy()
        ready = bank.hand[order].copy()
        repeated.append(turn(False))
        assert np.array_equal(resident, bank.stock[order]) and np.array_equal(ready, bank.hand[order])
    return jobs


def exposure(level, reverse, arm, restored):
    pos = A["ORBIT"]
    table = A["TABLE"]
    bank, coords, _ = A["PROBE"]["prepare"](
        MODE["TEMPLATE"], (level, 0, False, 0), reverse, changes=(),
        hands=tuple(tuple(h for h, _ in lane) for lane in table),
        counts=tuple(n for _, n in table[0]))
    numbers, _ = A["layout"](level, 0)
    path = list(dict.fromkeys(coords[z] for z in pos))
    def name(i):
        return int(bank.a.names[i // 2]) * 2 + int(i % 2)
    assert list(map(name, path)) == list(dict.fromkeys(numbers))
    roster = {name(u): u for i in path for u in [i, *map(int, bank.near[i])]}
    def neighbour(i):
        return name(i) if 0 <= i < bank.a.sink else None
    chart = {str(v): [[neighbour(int(i)) for i in bank.near[u]], [neighbour(int(i)) for i in bank.priority[u]]]
             for v, u in roster.items()}
    early = []
    for phase in A["ARMS"][arm]:
        for j in (-2, -1):
            i = (phase + j) % 8
            paid = MODE["PAY"](bank, coords[pos[i]])
            assert paid and list(map(int, paid[:2])) == [numbers[i],numbers[(i+1)%8]]
            early.append(paid)
    caller = path[0]
    old = len(bank.words(caller))
    # Rotation zero: A's native first door is its off-orbit clock bearing zero.
    clock = int(bank.near[caller, 0])
    code = 3 + bank.priority[caller].tolist().index(clock)
    n = 2 if level == 5 else 4
    ticks, cuts = 0, []
    while ticks < n:
        assert not bank.settled
        bank.advance(reverse=reverse, limit=1)
        new = bank.words(caller)
        add = sum(int(w) % 8 == code for w in new[old:])
        old = len(new)
        if not add:
            continue
        assert add == 1
        ticks += 1
        pages = {str(v): bank.words(u).tobytes().hex() for v, u in roster.items()}
        jobs = basket(bank, path, roster, False, restored)
        control = basket(bank, path, roster, True, None) if ticks == n else None
        cuts.append(dict(pages=pages, jobs=jobs, extra=control))
    bank.advance(reverse=reverse)
    assert bank.settled
    return dict(order=list(map(name, path)), clock=name(clock), chart=chart, early=early, cuts=cuts,
                caller=bank.words(caller).tobytes().hex())


def main():
    rows, repeats = {}, {}
    for level, reverse in ((5, False), (202, False), (202, True)):
        for arm in A["ARMS"]:
            key = f"{level}/{int(reverse)}/{arm}"
            repeats[key] = []
            rows[key] = exposure(level, reverse, arm, repeats[key])
        print("Completed", level, int(reverse), flush=True)
    for file, data in (("books.json.gz", rows), ("restored.json.gz", repeats)):
        raw = json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
        target = HERE / file
        if sys.argv[1:] == ["--record"] and not target.exists():
            target.write_bytes(gzip.compress(raw, mtime=0))
        assert gzip.decompress(target.read_bytes()) == raw


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    main()
