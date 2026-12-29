"""Independently operate two three-door readers after a common paired release."""

from collections import Counter
from dataclasses import replace
import gzip
from itertools import product
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAW = next(x for x in HERE.parents if x.name == "level_indexed_repair")
PAIR = (
    LAW
    / "experiments/particle_identification/joint/exit_charge/return_clock/two_products"
)
OLD = runpy.run_path(str(PAIR / "acquire.py"))
S, NATIVE, LAB, RING, RIM = (OLD[k] for k in ("S", "NATIVE", "LAB", "RING", "RIM"))
SOURCE = RING[2]
CATCHERS = (RIM[1], RIM[4])
GATES = (33358338, 32674307)
OUTPUTS = tuple(v for gate in GATES for v in S.chart(gate))
MARKERS = (33358348, 33358340, 33363996, 32674317, 32674309, 32676893)
DUMMY = RIM[0]
MODES = ("pair", "both", "left", "right", "blank")


def trial(mesh, ids, stock, initial, origin, setting, preset):
    hand = initial.copy()
    if preset:
        for gate, k in zip(GATES, setting, strict=True):
            hand[ids[gate]] = k
    cold = S.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
    assert cold.settled and not NATIVE["counts"](cold).any()
    if origin == "pair":
        birth = [SOURCE] * 2
    else:
        birth = [
            CATCHERS[0] if origin in ("both", "left") else DUMMY,
            CATCHERS[1] if origin in ("both", "right") else DUMMY,
        ]
    drive = []
    for gate, k in zip(GATES, setting, strict=True):
        k_paid = 0 if preset else k
        drive.extend([gate] * k_paid)
        drive.extend(S.chart(gate)[k_paid:])
    grants = Counter(ids[u] for u in [*birth, *drive, *MARKERS, *(MARKERS * 3)])
    bank = S.reserve(cold, grants)
    windows = []

    def act(funds, pays, *, optional=False):
        start = NATIVE["counts"](bank)
        counted = Counter(funds)
        S.advance_reserved(bank, {ids[u]: n for u, n in counted.items()}, limit=0)
        for u, n in counted.items():
            assert bank.funding_log[ids[u], int(start[ids[u]])][-1] == n
        if optional:
            for u in pays:
                assert NATIVE["mounted"](bank, [ids[u]]) in (0, 8)
        elif pays:
            assert NATIVE["mounted"](bank, [ids[u] for u in pays]) == 0
        windows.append([list(funds), NATIVE["delta"](bank, start)])

    ordinary = [SOURCE, SOURCE, RING[1], RING[3], RING[4]]
    act(birth, ordinary if origin == "pair" else [])
    act(
        drive,
        []
        if preset
        else [g for g, k in zip(GATES, setting, strict=True) for _ in range(k)],
    )
    act(MARKERS, MARKERS)
    # Each catcher can pay its first door. Only the occupied catcher can pay twice.
    act([], CATCHERS)
    act([], CATCHERS, optional=True)
    act([], GATES, optional=True)
    act(MARKERS * 3, [m for m in MARKERS for _ in range(3)])
    assert not bank.remaining and bank.stock[mesh.sink] == 1
    return windows


def acquire(width):
    mesh, ids, stock = LAB["apparatus"](width)
    initial = np.zeros_like(mesh.hand)
    for i, u in enumerate(RING):
        v = RIM[i] if i in (1, 4) else RING[(i + (1 if i in (0, 3) else -1)) % 6]
        initial[ids[u]] = S.chart(u).index(v)
    for catcher, gate in zip(CATCHERS, GATES, strict=True):
        initial[ids[catcher]] = (S.chart(catcher).index(gate) - 1) % 3
        stock[ids[gate]] = 1
    for marker, out in zip(MARKERS, OUTPUTS, strict=True):
        initial[ids[marker]] = S.chart(marker).index(out)
        assert set(S.chart(marker)).intersection(OUTPUTS) == {out}
        stock[ids[marker]] = 1
    watched = set([*RING, *RIM, *GATES, *OUTPUTS, *MARKERS])
    watched |= {v for u in tuple(watched) for v in S.chart(u)}
    drains = {v for u in watched for v in S.chart(u) if S.drain(v // 2)}
    watched -= drains
    names = {i: u for u, i in ids.items()}
    output = {
        "chart": {str(u): list(S.chart(u)) for u in sorted(watched)},
        "drains": sorted(drains),
        "experiments": {},
    }
    for reverse in (False, True):
        order = mesh.priority
        if reverse:
            order = np.sort(mesh.near, axis=1)
            order[order == mesh.sink] = -1
        mount = replace(mesh, priority=order)
        for a, b in product(range(3), repeat=2):
            for origin, preset in [*((k, False) for k in MODES), ("pair", True)]:
                key = f"{int(reverse)}/{a}{b}/{origin}/{'preset' if preset else 'paid'}"
                windows = trial(mount, ids, stock, initial, origin, (a, b), preset)
                for _, words in windows:
                    for key_u in words:
                        u = int(key_u)
                        neighbours = output["chart"][key_u]
                        payers = [names[v] for v in order[ids[u]] if v >= 0]
                        assert (
                            sorted(
                                (v for v in neighbours if v not in drains),
                                reverse=not reverse,
                            )
                            == payers
                        )
                        for k, v in enumerate(neighbours):
                            assert mesh.near[ids[u], k] == (
                                mesh.sink if v in drains else ids[v]
                            )
                output["experiments"][key] = windows
    return output


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(4)
    assert data == acquire(6)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "books.json.gz"
    if sys.argv[1:] and not path.exists():
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
    print("Two collars agree on all separately addressed paid and preset captures.")
