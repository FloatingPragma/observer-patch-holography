"""Apply three balanced pulse orders after receiving a single or joint release."""

from dataclasses import replace
from pathlib import Path
import gzip
import json
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = HERE.parents[5]
PREP = LAW / "openwave/charge/single_parent_preparation"
LAB = runpy.run_path(str(PREP / "acquire.py"))
S, RING, RIM, SOURCE = (LAB[k] for k in ("S", "RING", "RIM", "SOURCE"))
NATIVE = LAB["LAB"]["NATIVE"]

# Shortest singly reachable example for each actual pair catcher, ties lexical.
CASES = [
    ("122000", 2),
    ("012000", 2),
    ("002000", 1),
    ("002100", 0),
    ("002010", 0),
    ("002001", 0),
]


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def acquire(width):
    mesh, ids, stock = LAB["MOUNT"]["apparatus"](width)
    global_id = {i: u for u, i in ids.items()}
    paired = load(LAB["BASE"] / "books.json.gz")
    singles = load(PREP / "books.json.gz")
    parked = load(PREP / "setup.json.gz")
    groups = []
    for pr in range(2):
        priority = mesh.priority
        if pr:
            priority = np.sort(mesh.near, axis=1)
            priority[priority == mesh.sink] = -1
        roster, cases = {}, {}

        def cold(opening, source_door, last_link=False):
            hand = np.zeros_like(mesh.hand)
            hand[[ids[u] for u in RING]] = list(map(int, opening))
            hand[ids[SOURCE]] = source_door
            if last_link:
                hand[ids[payer]] = S.chart(payer).index(target)
            return S.Settlement(
                replace(mesh, hand=hand, stock=stock, priority=priority)
            ).advance()

        def receipts(bank, start):
            words = NATIVE["delta"](bank, start)
            for name in words:
                if name not in roster:
                    h = ids[int(name)]
                    roster[name] = [
                        [global_id.get(int(v), -1) for v in row]
                        for row in (mesh.near[h], priority[h])
                    ]
            return words

        for index, (opening, door) in enumerate([*CASES, ("222012", 0)]):
            adjusted = index == len(CASES)
            target = RIM[3 if adjusted else index]
            payer = RING[3 if adjusted else index]
            neighbours = S.chart(target)
            assert neighbours[2] == payer and set(neighbours[:2]).isdisjoint(RING + RIM)
            modes = {}
            for mode in ("solo", "pair", "last", "local", "blank"):
                bank = cold(opening, 2 if mode == "pair" else door, mode == "last")
                start = NATIVE["counts"](bank)
                setup = {}
                if mode == "solo" and adjusted:
                    aid = parked[pr][opening + "/parked"]
                    assert aid["door"] == door
                    donor = ids[aid["donor"]]
                    bank = S.reserve(bank, [donor])
                    S.advance_reserved(bank, [donor], limit=0)
                    assert NATIVE["mounted"](bank, [donor]) == 0
                    setup = receipts(bank, start)
                    assert setup == aid["prepare"]
                    start = NATIVE["counts"](bank)
                grants = dict(
                    solo=[SOURCE],
                    pair=[SOURCE, SOURCE],
                    last=[payer],
                    local=[target],
                    blank=[],
                )[mode]
                funds = [ids[u] for u in grants]
                bank = S.reserve(bank, funds)
                if mode in ("last", "local") or (mode == "solo" and adjusted):
                    S.advance_reserved(bank, funds, limit=0)
                    route = (
                        [payer]
                        if mode == "last"
                        else [SOURCE, payer]
                        if adjusted and mode == "solo"
                        else []
                    )
                    for u in route:
                        assert NATIVE["mounted"](bank, [ids[u]]) == 0
                else:
                    S.advance_reserved(bank, funds)
                    assert bank.settled
                science = receipts(bank, start)
                if mode == "pair":
                    cuts = paired["groups"][pr]["survey"][opening]
                    assert science == {
                        k: "".join(c.get(k, "") for c in cuts)
                        for k in set().union(*cuts)
                    }
                if mode == "solo":
                    expected = (
                        parked[pr][opening + "/parked"]["release"]
                        if adjusted
                        else (
                            singles[pr]["rows"][opening][{2: "A", 0: "B", 1: "C"}[door]]
                        )
                    )
                    assert science == expected
                assert not any(bank.mask[ids[u]] for u in (*neighbours, target))
                trials = []
                for first in range(3):
                    budget = {ids[u]: 4 for u in neighbours}
                    probe = S.reserve(bank, budget)
                    S.advance_reserved(probe, budget, limit=0)
                    steps = []
                    for j in range(3):
                        sender = neighbours[(first + j) % 3]
                        before = NATIVE["counts"](probe)
                        credit = int(probe.credit[ids[target]])
                        for _ in range(3):
                            assert NATIVE["mounted"](probe, [ids[sender]]) == 0
                            if probe.credit[ids[target]] > credit:
                                break
                        assert probe.credit[ids[target]] == credit + 1
                        result = NATIVE["mounted"](probe, [ids[target]])
                        assert result in (0, 8)
                        steps.append(receipts(probe, before))
                    price, job = LAB["first_job"](probe, ids, target)
                    trials.append(dict(steps=steps, price=price, job=job))
                    assert probe.stock[mesh.sink] == 0
                modes[mode] = dict(setup=setup, release=science, trials=trials)
            cases[opening] = dict(target=target, payer=payer, modes=modes)
        groups.append(dict(roster=roster, cases=cases))
    return groups


if __name__ == "__main__":
    assert __debug__ and sys.argv[1:] in ([], ["--record"])
    groups = acquire(3)
    assert groups == acquire(6)
    raw = json.dumps(groups, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("210 three-pulse trials reproduced on each Level 202 collar.")
