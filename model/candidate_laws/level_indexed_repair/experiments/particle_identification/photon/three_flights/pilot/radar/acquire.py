"""Return a marked answer from the optical catcher and date it at both ends."""

import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "clock.py"))
physics, design = LAB["physics"], LAB["d"]
S, C, M, G = LAB["S"], LAB["C"], LAB["M"], LAB["G"]
MIRROR_PILOT, INLET = 167, 162


def exposure(mesh, loc, paths, tick, trigger, wait, reverse, mode):
    science, turns, mask, reference, closing = paths
    # The former closing path carries an answer back to the source.
    backward = closing[::-1]
    hand, stock = np.zeros_like(mesh.hand), np.zeros_like(mesh.stock)
    for route in (science, reference, backward):
        for u, v in zip(route[1:-1], route[2:]):
            assert not stock[loc[u]]
            stock[loc[u]] = 1
            hand[loc[u]] = physics["chart"](u).index(v)
    for j, (u, v) in enumerate(turns):
        stock[loc[v]] = 1
        step = int(not (mask >> j & 1))
        for x, y in ((u, v), (v, u)):
            hand[loc[x]] = (physics["chart"](x).index(y) + step) % 3
    hands = {C: MIRROR_PILOT, S: G}
    for u, v in hands.items():
        hand[loc[u]] = physics["chart"](u).index(v)
    stock[loc[G]] = 0
    stock[loc[M]] = 1 + 3 * 48
    stock[loc[MIRROR_PILOT]] = 1 + 3 * (4 if mode == "short" else 48)
    stock[loc[S]] = 4
    if mode == "no-science":
        stock[loc[science[1]]] = 0
    if mode == "local-source":
        stock[loc[164]] = 1
    priority = np.sort(np.where(mesh.near == mesh.sink, -1, mesh.near), axis=1)
    corder = (1601, 417, 167) if reverse else (417, 1601, 167)
    priority[loc[C]] = [loc[v] for v in corder]
    labels = np.zeros_like(mesh.mask)
    labels[loc[C]] = 1
    bank = physics["Settlement"](
        replace(mesh, hand=hand, stock=stock, mask=labels, priority=priority)
    )
    # Records decide when each shutter can spend. Neither clock sees a service index.
    source_pilot_op = 3 + list(priority[loc[G]]).index(loc[M])
    event_op = 3 + corder.index(417 if trigger == "science" else 1601)
    mirror_pilot_op = 3 + corder.index(MIRROR_PILOT)
    protect = np.array([loc[h] for h in (1577, 2033, 164, G, C, INLET, closing[1])])
    view = LAB["View"](*(getattr(bank, key).ctypes.data for key in LAB["FIELDS"]))
    while not bank.settled:
        gate_ready = np.count_nonzero(bank.words(loc[G]) % 8 == source_pilot_op) >= tick
        taped = bank.words(loc[C]) % 8
        event = np.flatnonzero(taped == event_op)
        ready = (
            bool(len(event))
            and np.count_nonzero(taped[event[0] + 1 :] == mirror_pilot_op) >= wait + 1
        )
        # The pilot closes this same local receipt group, then any additional wait.
        limits = np.array(
            [
                1,
                1,
                1,
                1 + int(gate_ready and not bank.debit[loc[G]]),
                1 + int(ready and not bank.debit[loc[C]] and mode != "mute"),
                1 + int(bank.mask[loc[INLET]] and not bank.debit[loc[INLET]]),
                1 + int(bank.mask[loc[closing[1]]] and not bank.debit[loc[closing[1]]]),
            ]
        )
        held = np.maximum(bank.stock[protect] - limits, 0)
        bank.stock[protect] -= held
        try:
            error = LAB["native"]().advance(
                ctypes.byref(view),
                bank.a.sink,
                bank.a.bea,
                bank.front.shape[1],
                False,
                1,
            )
        finally:
            bank.stock[protect] += held
        assert not error
    assert not bank.stock[mesh.sink] and stock.sum() == bank.stock.sum()
    return {
        str(h): bank.words(i).tobytes().hex()
        for h, i in loc.items()
        if bank.credit[i] + bank.debit[i]
    }


def acquire(width):
    reference, _, closing = design["find"]()
    options = {
        key: (route, sides, mask, reference, closing)
        for key, route, sides, mask in design["experiments"]()
        if key.startswith("s") or key in ("g0", "g1", "g3", "g7", "g15")
    }
    nodes = set(reference) | set(closing) | {164, 1577, 2033}
    for path, sides, _, _, _ in options.values():
        nodes.update(path)
        nodes.update(v for u, v in sides)
    for _ in range(width):
        nodes |= {v for h in nodes for v in physics["chart"](h)}
    mesh = physics["native_map"](nodes)
    loc = {2 * h + k: 2 * i + k for i, h in enumerate(mesh.names) for k in (0, 1)}
    output = {}
    for name, paths in options.items():
        for trigger in ("science", "reference"):
            for tick in (1, 2, 3, 4, 5, 6):
                for reverse in (False, True):
                    key = f"{name}/{trigger}/{tick}/0/{int(reverse)}/on"
                    output[key] = exposure(
                        mesh, loc, paths, tick, trigger, 0, reverse, "on"
                    )
        if name in ("g0", "s4.1"):
            for mode, wait in (
                ("mute", 0),
                ("no-science", 0),
                ("short", 0),
                ("local-source", 0),
                ("on", 1),
            ):
                for trigger in ("science", "reference"):
                    key = f"{name}/{trigger}/3/{wait}/0/{mode}"
                    output[key] = exposure(
                        mesh, loc, paths, 3, trigger, wait, False, mode
                    )
    return output


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. Use --record once for a new acquisition.")
    data = acquire(2)
    assert data == acquire(3)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "returns.json.gz"
    if sys.argv[1:]:
        with path.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(path.read_bytes())
    print(len(data), "matched optical radar exposures on both patch collars")
