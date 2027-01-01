"""Advance on A's receipts, with one optional grant per collector door."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE.parent / "reciprocity.py"))
E = R["E"]
A = 3
P = 2
SWEEPS = {"four": 4, "nine": 9, "control": 9, "interior": 148}
SETTINGS = tuple(SWEEPS)


def replies(row, log):
    """P's receipts from A between payments to A, followed by the final tail."""
    a = row["sites"][A]
    out = row["doors"][P].index(a)
    incoming = 3 + row["inlets"][P].index(a)
    marks = [j for j, x in enumerate(log) if x == out] + [len(log)]
    values = [log[i + 1 : j].count(incoming) for i, j in zip(marks, marks[1:])]
    assert set(values) <= {0, 1}
    return values


def controller(row, w, doors, base, setting, p_log, readings):
    """Train on the original release. Use P's past at each ordinary payment."""
    size = 22 if w == 0 else 54
    bits = replies(row, bytes.fromhex(row["books"][P]))[81:136]
    chart = {}
    for i, state in enumerate(base):
        key = tuple((bits * 2)[55 + i - size : 55 + i])
        flags = E["flags"](E["sample"](state, doors, w)[0])
        assert chart.setdefault(key, flags) == flags
    paid = replies(row, p_log)
    memory = paid[:81]
    i = 0
    for sweep in range(SWEEPS[setting]):
        for _ in range(55):
            x, z = chart[tuple(memory[-size:])]
            if setting == "interior":
                doubles = int(sweep // 4 < 8 and not x) + int(sweep % 4 == 0 and z)
            elif setting == "four":
                doubles = int(sweep < 2 and not x) + int(sweep % 2 and z)
            else:
                doubles = int(not z) + int(setting == "nine" and sweep < 4 and x)
            stop = i + 2**doubles
            # Compare with the two local reports, then advance P's memory.
            assert (x, z) == E["flags"](E["sample"](readings[i], doors, w)[0])
            assert all(s == readings[i] for s in readings[i:stop])
            assert all(paid[81 + j] == 1 for j in range(i, stop - 1))
            memory.append(paid[81 + stop - 1])
            i = stop
    assert i == len(readings)


def trial(row, w, doors, base, setting):
    """Reconstruct each funding cut from compact working books."""
    ids = row["sites"] + [row["sink"]]
    exits = [[ids.index(v) for v in line] for line in row["doors"]]
    takes = [[ids.index(v) for v in line if v >= 0] for line in row["inlets"]]
    n = len(exits)
    assert n == 7 and ids[A] == row["sites"][-4]
    hold = tuple(i for i in range(A, n) for v in exits[i] if v == n)
    assert len(hold) == 5
    hand = row["first"][:]
    logs = [bytearray() for _ in range(n)]
    last = [None] * n
    lane = 0
    schedule = []

    def grant(batch):
        nonlocal lane
        count = [batch.count(i) for i in range(n)] + [0]
        hits = 0
        while sum(count[:n]):
            sent = [set() for _ in range(n)]
            for i in range(n):
                if ids[i] % 2 == lane:
                    for _ in range(min(3, count[i])):
                        k = hand[i]
                        logs[i].append(k)
                        last[i] = k
                        hand[i] = (k + 1) % 3
                        v = exits[i][k]
                        sent[i].add(v)
                        count[i] -= 1
                        count[v] += 1
            for i, peers in enumerate(takes):
                for k, v in enumerate(peers):
                    if i in sent[v]:
                        logs[i].append(3 + k)
                        hits += int(i == A and v == P)
            lane = 1 - lane
        assert count[n] == len(batch)
        schedule.append((batch, tuple(map(len, logs))))
        return hits

    def entrance():
        for _ in range(3):
            hits = grant((P,))
            if hits:
                assert hits == 1
                return
        raise AssertionError("P missed A")

    for _ in range(81):
        entrance()
    u = 2 - w
    selected = doors[u].index(-1 if u == 0 else 4)
    readings, starts = [], []
    total = SWEEPS[setting]
    for sweep in range(total):
        for _ in range(55):
            state = tuple(last[A:])
            starts.append(state)
            # Only the previous issues at W and U enter the decision.
            x = state[u] != selected and doors[u][state[u]] != 1
            away = doors[w][state[w]] != 3
            if setting == "interior":
                visits = (1 + (sweep < 32 and not x)) * (
                    1 + (sweep % 4 == 0 and not away)
                )
            elif setting == "four":
                visits = (1 + (sweep < 2 and not x)) * (1 + (sweep % 2 and not away))
            else:
                visits = (1 + away) * (1 + (setting == "nine" and sweep < 4 and x))
            for i in range(visits):
                assert state == tuple(last[A:])
                readings.append(state)
                before = list(map(len, logs))
                entrance()
                if i + 1 < visits:
                    assert not grant(hold)
                    for v in range(A, n):
                        assert sum(t < 3 for t in logs[v][before[v] :]) == 3
                    assert tuple(last[A:]) == state
    assert starts == list(base) * total and tuple(last[A:]) == base[0]
    assert logs[A].count(3 + takes[A].index(P)) == len(readings) + 81
    return readings, schedule, logs


def score(words, w, doors, setting):
    hist = Counter(words)
    assert len(hist) == 55
    for state, count in hist.items():
        x, z = E["flags"](E["sample"](state, doors, w)[0])
        if setting == "interior":
            assert count == (45 - 8 * x) * (4 + z)
        elif setting == "four":
            assert count == (3 - x) * (2 + z)
        else:
            assert count == (9 + 4 * (setting == "nine") * x) * (2 - z)
    # Read D and the path reports only after fixing the entire funding schedule.
    observations = [R["chains"](s, doors, w) for s in words]
    c = E["census"](observations, lambda _: 1)
    if setting == "interior":
        assert (c["N"], c["bw"], c["ub"], c["uw"], c["p"], c["volume"]) == (
            9900,
            1524,
            1530,
            1620,
            2180,
            540,
        )
        assert E["geometry"](E["probabilities"](c)) == (F(127, 45), F(17, 6))
        assert tuple(c["F" + v] for v in "UBW") == (180, 508, 1344)
        for k in "01":
            assert tuple(c["G" + v + k] for v in "UBW") == (225, 635, 1680)
    elif setting == "four":
        assert (c["N"], c["bw"], c["ub"], c["p"], c["volume"]) == (330, 48, 54, 68, 18)
        assert E["geometry"](E["probabilities"](c)) == (F(8, 3), F(3))
        assert tuple(c["F" + v] for v in "UBW") == (6, 16, 42)
        for k in "01":
            assert tuple(c["G" + v + k] for v in "UBW") == (9, 24, 63)
    elif setting == "nine":
        assert c["volume"] == 54
        assert (c["N"], c["bw"], c["ub"], c["p"]) == (990, 186, 126, 274)
        assert E["geometry"](E["probabilities"](c)) == (F(31, 9), F(7, 3))
        assert tuple(c["F" + v] for v in "UBW") == (18, 62, 168)
        for k in "01":
            assert tuple(c["G" + v + k] for v in "UBW") == (9, 31, 84)
    else:
        assert (
            c["N"] == 846 and c["volume"] == 54 and F(c["volume"], c["N"]) != F(3, 55)
        )


def native(row, schedule, logs, reverse):
    from dataclasses import replace
    import numpy as np

    sys.path.insert(0, str(HERE.parents[2]))
    from continuation import advance_reserved, reserve
    from engine import Settlement
    from opening import prepare

    a = prepare(row["level"], seed=1477, reverse_priority=row["reverse"])
    ids = row["sites"]
    active = np.zeros_like(a.active)
    active[ids] = True
    doors = np.full_like(a.near, a.sink)
    inlets = np.full_like(a.priority, -1)
    for i in ids:
        doors[i] = [v if v in ids else a.sink for v in a.near[i]]
        peers = [v for v in a.priority[i] if v in ids]
        inlets[i, : len(peers)] = peers
    assert a.hand[ids].tolist() == row["first"]
    assert doors[ids].tolist() == row["doors"] and inlets[ids].tolist() == row["inlets"]
    setup = replace(
        a,
        active=active,
        stock=active.astype(np.int32),
        near=doors,
        priority=inlets,
        mask=np.zeros_like(a.mask),
        sources=[],
    )
    funds = Counter(ids[i] for batch, _ in schedule for i in batch)
    bank = reserve(Settlement(setup), funds)
    for batch, sizes in schedule:
        advance_reserved(bank, [ids[i] for i in batch], reverse=reverse)
        assert bank.settled
        assert all(
            bank.credit[v] + bank.debit[v] == size
            for v, size in zip(ids, sizes, strict=True)
        )
    assert not bank.remaining and bank.stock[a.sink] == funds.total()
    assert all(
        bank.words(v).tobytes() == book for v, book in zip(ids, logs, strict=True)
    )


def main(use_native):
    raw = decompress((E["FOUR"] / "books.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "264a80bc1e7e97ea3a82ae38d42497f719d4813bf87177f1c2fc5c1645bc4028"
    )
    counts = Counter()
    for row in json.loads(raw):
        if row["funds"] != 5400:
            continue
        w, doors, words, n, overlaps = E["R"]["replay"](row)
        assert overlaps == 0
        base = E["R"]["trips"](doors, words, n)[81:136]
        for setting in SETTINGS:
            readings, schedule, logs = trial(row, w, doors, base, setting)
            controller(row, w, doors, base, setting, logs[P], readings)
            score(readings, w, doors, setting)
            counts[w, setting] += 1
            if use_native:
                for reverse in (False, True):
                    native(row, schedule, logs, reverse)
    assert counts == Counter({p: 6 for p in product((0, 2), SETTINGS)})
    print("12 openings per setting. Triples 18/330, 54/990, 540/9900. Control 54/846.")
    print("D to U,B,W: 180 508 1344. Each numbered return: 225 635 1680.")
    print("D to U,B,W: 6 16 42. Each numbered return: 9 24 63.")
    print("D to U,B,W: 18 62 168. Each numbered return: 9 31 84.")
    if use_native:
        print("All native books and funding cuts agree under both traversals.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--native"]):
        raise SystemExit("Run with assertions. Optional: --native")
    main(bool(sys.argv[1:]))
