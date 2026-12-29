"""Pool selected actual deposits at one receiver and pay its first task."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parent / "acquire.py"))
S, RING, RIM, NATIVE = (LAB["S"], LAB["RING"], LAB["RIM"], LAB["TRI"]["PAIR"]["NATIVE"])
# Each high path shares a terminal segment with a low path on the same arm.
METER = 33360908
PATHS = {
    1: [
        33358343,
        33358338,
        33363973,
        33363996,
        33363999,
        33363992,
        33363981,
        33360914,
        33360919,
        33360916,
        33360923,
        33360906,
        33360911,
        METER,
    ],
    2: [
        33363974,
        33363971,
        33360900,
        33360925,
        33360926,
        33360923,
        33360906,
        33360911,
        METER,
    ],
    3: [33360903, 33360898, 32674309, 32674332, 32674323, METER],
    4: [32674310, 32674307, 32674328, 32674335, 32674332, 32674323, METER],
}
MENU = ("", "1", "2", "3", "4", "14", "41", "23", "32", "13", "24")
STANDARDS = {"standards": "1234", "std-low1": "1", "std-low4": "4", "std-highs": "23"}


def acquire(width):
    visit = set(RING + RIM).union(*PATHS.values())
    witness = S.chart(METER)[0]
    for _ in range(width):
        visit |= {v for u in visit for v in S.chart(u)}
    mesh = S.native_map(visit)
    ids = {2 * h + k: 2 * i + k for i, h in enumerate(mesh.names) for k in (0, 1)}
    stock = np.zeros_like(mesh.stock)
    hand = np.zeros_like(mesh.hand)
    stock[[ids[u] for u in RING]] = 1
    hand[[ids[u] for u in RING]] = LAB["HANDS"]
    for i, path in PATHS.items():
        assert path[0] == RIM[i] and S.chart(path[0])[0] == path[1]
        for u, v in zip(path[:-1], path[1:], strict=True):
            hand[ids[u]] = S.chart(u).index(v)
        stock[[ids[u] for u in path[1:-1]]] = 1
    used = set(RING + RIM + (witness,)).union(*PATHS.values())

    def service(bank, u):
        old = NATIVE["counts"](bank)
        code = NATIVE["mounted"](bank, [ids[u]])
        return [code, NATIVE["delta"](bank, old)]

    def add(bank, stations):
        funds = [ids[u] for u in stations]
        child = S.reserve(bank, funds)
        S.advance_reserved(child, funds, limit=0)
        return child

    def query(base, choice):
        # All four catchers receive the same fixed query grants in every exposure.
        bank = add(base, RIM[1:5])
        routes = [[service(bank, u) for u in PATHS[int(c)][:-1]] for c in choice]
        bank = S.reserve(bank, [ids[METER]] * 2)
        task = [service(bank, METER)]
        while task[-1][0] == 8:
            assert len(task) <= 2
            S.advance_reserved(bank, [ids[METER]], limit=0)
            task.append(service(bank, METER))
        return dict(routes=routes, task=task)

    groups = []
    for reverse in (False, True):
        priority = mesh.priority
        if reverse:
            priority = np.sort(mesh.near, axis=1)
            priority[priority == mesh.sink] = -1
        roster = {
            str(u): [
                list(S.chart(u)),
                [
                    2 * mesh.names[j // 2] + int(j % 2)
                    for j in priority[ids[u]]
                    if j >= 0
                ],
            ]
            for u in used
        }
        cold = S.Settlement(
            replace(mesh, stock=stock, hand=hand, priority=priority)
        ).advance()
        assert cold.settled and not NATIVE["counts"](cold).any()
        cases = {}
        for name in ("AB", "BA", "dark", "fresh-A", "fresh-B", "fresh-off", *STANDARDS):
            bank, stages = cold, []
            if name in ("fresh-B", "fresh-off"):
                # A's original first stage paid twice at A and once at ring site 2.
                # Prepare those ready doors, keeping the four detectors fresh.
                changed = hand.copy()
                for i, count in ((3, 2), (2, 1)):
                    changed[ids[RING[i]]] = (int(changed[ids[RING[i]]]) + count) % 3
                bank = S.Settlement(
                    replace(mesh, stock=stock, hand=changed, priority=priority)
                ).advance()
                assert bank.settled and not NATIVE["counts"](bank).any()
            if name in STANDARDS:
                bank = add(cold, [RIM[int(i)] for i in STANDARDS[name]])
                bank.advance()
                assert bank.settled and not NATIVE["counts"](bank).any()
            sequence = {"AB": "AB", "BA": "BA", "fresh-A": "A", "fresh-B": "B"}.get(
                name, ""
            )
            if sequence:
                for label in sequence:
                    u = {"A": RING[3], "B": RING[4]}[label]
                    bank = add(bank, [u, u])
                    cuts = []
                    while not bank.settled:
                        old = NATIVE["counts"](bank)
                        bank.advance(limit=1)
                        delta = NATIVE["delta"](bank, old)
                        if delta:
                            cuts.append(delta)
                    stages.append(cuts)
            menu = MENU
            if name.startswith("fresh-") or name == "dark":
                menu += ("142", "143")
            if name.startswith("std-") or name == "dark":
                menu += ("1234",)
            cases[name] = dict(
                science=stages, queries={key: query(bank, key) for key in menu}
            )
        groups.append(dict(roster=roster, cases=cases))
    return dict(
        paths=PATHS, query_grants=RIM[1:5], meter=METER, witness=witness, groups=groups
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions; --record creates a missing archive.")
    result = acquire(2)
    assert result == acquire(5)
    raw = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "books.json.gz"
    if sys.argv[1:] and not target.exists():
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print("Both physical collars reproduce the common task and its controls.")
