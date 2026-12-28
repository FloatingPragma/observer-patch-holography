"""Read only physical door rosters, compact journals and the registered trial menu."""

import argparse
import gzip
import json
from collections import Counter
from itertools import product
from pathlib import Path

HERE = Path(__file__).resolve().parent
F, G = 33358361, 33363999
FIRST = (33358338, 33358348)
TASK = (33363992, 33363994)
WITNESS = (33363981, 33363989)
CLOSE = (33360914, 33364082)
BYSTANDERS = ((32677318, 32676932), (33360928, 33360932))
DRAINS = (32677315, 33360935)
SOURCES = (32670748, 32676866, 33358336)


def read_books(block, roster):
    local, sends, receives = {}, Counter(), Counter()
    for key, raw in block.items():
        doors, payers = roster[key]
        u = int(key)
        local[u] = []
        for code in bytes.fromhex(raw):
            side, tag = code % 8, code // 8
            assert side < 6
            if side < 3:
                peer = doors[side]
                sends[u, peer, tag] += 1
                local[u].append(("out", peer, tag))
            else:
                peer = payers[side - 3]
                receives[peer, u, tag] += 1
                local[u].append(("in", peer, tag))
    # A physical collector has no working receiver. Every other paid ticket matches.
    assert receives == Counter(
        {t: n for t, n in sends.items() if t[1] // 2 % 257 != 139}
    )
    return local, sends


def meter(roster, support, reporters):
    # One independent coefficient for the 36 pre-enrolled working sites, up to sign.
    rim = {v for u in support for v in roster[str(u)][0]}
    assert set(reporters) == set(support) | {v for v in rim if v // 2 % 257 != 139}
    rows = [[int(v in roster[str(u)][0]) for u in support] for v in reporters]
    pivots = []
    for j in range(len(support)):
        pos = next((i for i in range(len(pivots), len(rows)) if rows[i][j]), None)
        if pos is None:
            continue
        k = len(pivots)
        rows[k], rows[pos] = rows[pos], rows[k]
        rows[k] = [(x * rows[k][j]) % 3 for x in rows[k]]
        for i, row in enumerate(rows):
            if i != k and row[j]:
                rows[i] = [(a - row[j] * b) % 3 for a, b in zip(row, rows[k])]
        pivots.append(j)
    (free,) = set(range(len(support))) - set(pivots)
    vector = {support[j]: -rows[i][free] % 3 for i, j in enumerate(pivots)}
    vector[support[free]] = 1
    sign = vector[SOURCES[1]]
    q = {u: (w * sign) % 3 for u, w in vector.items()}
    assert Counter(q.values()) == {1: 18, 2: 18}
    offsets = {}
    for u in reporters:
        tab = [0]
        for v in roster[str(u)][0]:
            tab.append((tab[-1] + q.get(u, 0) - q.get(v, 0)) % 3)
        assert tab.pop() == 0
        offsets[u] = tab
    return q, offsets


def check():
    with gzip.open(HERE / "books.json.gz") as stream:
        data = json.load(stream)
    with gzip.open(HERE / "inventory.json.gz") as stream:
        inv = json.load(stream)
    assert len(data["exposures"]) == len(inv["probes"]) == 320
    q, offsets = meter(inv["rosters"][0], inv["support"], inv["reporters"])
    assert [q.get(u, 0) for u in SOURCES] == [0, 1, 2]
    assert [[q.get(u, 0) for u in pair] for pair in BYSTANDERS] == [[0, 1], [0, 1]]
    scores, inventories, profiles = {}, {}, {}
    for row, probe in zip(data["exposures"], inv["probes"]):
        p, tag, mode = row["priority"], row["tagged"], row["mode"]
        a, b = row["turns"]
        x, y = row["bystanders"]
        key = (p, tag, a, b, x, y, mode)
        assert key not in scores
        roster = data["rosters"][p]
        setup_local, before = read_books(row["setup"], roster)
        setting = Counter(
            {(BYSTANDERS[0][x], DRAINS[0], 0): 1, (BYSTANDERS[1][y], DRAINS[1], 0): 1}
        )
        if a:
            setting[F, FIRST[0], 0] += 1
        if b:
            setting[G, TASK[0], 0] += 1
        assert before == setting
        science, sends = read_books(row["science"], roster)
        closing, _ = read_books(row["closing"], roster)
        work = []
        for u, t, closer in zip(WITNESS, TASK, CLOSE):
            clock = [e for e in science.get(u, []) + closing[u] if e[0] == "in"]
            assert clock[-1][1] == closer and all(e[1] == t for e in clock[:-1])
            work.append(len(clock) - 1)
        first = [e[1] for e in science.get(F, []) if e[0] == "out"]
        signal = (first[0] if first else None, *work)
        scores[key] = signal
        if mode.isdecimal() or mode == "standard":
            start = F if mode == "standard" else int(mode)
            cursor = start
            legs = []
            while cursor != WITNESS[b]:
                (edge,) = [e for e in science[cursor] if e[0] == "out"]
                assert edge[2] == tag and len(legs) < 40
                legs.append((cursor, edge[1], tag))
                cursor = edge[1]
            assert Counter(legs) == sends
            if mode.isdecimal():
                assert len(legs) == 21 and legs[12][1] == 33358363
                assert legs[14][1] == F
            assert (F, FIRST[a], tag) in legs and (G, TASK[b], tag) in legs
        raw = 0
        read_books(probe, inv["rosters"][p])
        grants = Counter(
            (
                F if a else FIRST[0],
                G if b else TASK[0],
                BYSTANDERS[0][x],
                BYSTANDERS[1][y],
                *CLOSE,
            )
        )
        if mode != "blank":
            standards = {"standard": F, "task0": TASK[0], "task1": TASK[1]}
            grants[int(mode) if mode.isdecimal() else standards[mode]] += 1
        for u, table in offsets.items():
            # Each reporter can check its own stock term against the preparation.
            balance = grants[u]
            for block in (setup_local, science, closing):
                balance += sum(
                    1 if event[0] == "in" else -1 for event in block.get(u, [])
                )
            assert balance == 0, (key, u, balance)
            side = next(
                code % 8 for code in bytes.fromhex(probe[str(u)]) if code % 8 < 3
            )
            raw += table[side]
        inventories[key] = raw % 3
        if mode.isdecimal() and not tag:
            profiles[key] = [
                row["science"].get(str(u), "")
                for u in (F, *FIRST, 33363996, G, *TASK, *WITNESS)
            ]
    signed = {}
    classes = 0
    for p, a, b, x, y in product((0, 1), repeat=5):

        def k(mode, mark=0):
            return (p, mark, a, b, x, y, mode)

        assert scores[k("blank")] == (None, 0, 0)
        assert scores[k("task0")] == (None, 1, 0)
        assert scores[k("task1")] == (None, 0, 1)
        blank = inventories[k("blank")]
        base = inventories[p, 0, a, b, 0, 0, "blank"]
        assert (blank - base) % 3 == (x + y) % 3
        standard = scores[k("standard")]
        assert standard == (FIRST[a], int(b == 0), int(b == 1))
        for donor in SOURCES:
            mode = str(donor)
            for tag in (0, 1):
                assert scores[k(mode, tag)] == standard
                diff = (inventories[k(mode, tag)] - base) % 3
                assert diff == (q.get(donor, 0) + x + y) % 3
                assert (inventories[k(mode, tag)] - blank) % 3 == q.get(donor, 0)
                signed.setdefault((a, b), set()).add(diff)
            assert profiles[k(mode)] == profiles[k(str(SOURCES[0]))]
        classes += 1
    assert all(v == {0, 1, 2} for v in signed.values())
    return dict(
        exposures=len(scores),
        donorFlights=6 * classes,
        unmarkedDonorFlights=3 * classes,
        calibratedSettings=classes,
        paidLegsPerFlight=21,
        inventoryReporters=len(offsets),
        workOutcomes=[[1, 0], [0, 1]],
        readingsAtEachTurnPair=[0, 1, 2],
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions for verification.")
    report = check()
    path = HERE / "readings.json"
    if args.record and not path.exists():
        path.write_text(json.dumps(report, indent=2) + "\n")
    assert report == json.loads(path.read_text())
    print(report)
