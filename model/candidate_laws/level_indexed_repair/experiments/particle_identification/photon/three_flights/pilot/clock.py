"""Open a local shutter on an observed receipt from a separately funded motor."""

import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
p = run_path(str(HERE / "acquire.py"))
physics, d = p["physics"], p["d"]
from engine import View, FIELDS, native  # noqa: E402

S, C, M, G = p["S"], p["C"], p["M"], p["G"]


def exposure(bank, loc, tick):
    gate = loc[G]
    motor = loc[M]
    motor_receipt = 3 + list(bank.a.priority[gate]).index(motor)
    protected = np.array([loc[1577], loc[2033], gate])
    view = View(*(getattr(bank, name).ctypes.data for name in FIELDS))
    while not bank.settled:
        ready = (
            np.count_nonzero(bank.words(gate) == motor_receipt) >= tick
            and bank.debit[gate] == 0
        )
        limits = np.array([1, 1, 1 + int(ready)])
        # Withhold excess capacity at the three apparatus sites for one visit.
        held = np.maximum(bank.stock[protected] - limits, 0)
        bank.stock[protected] -= held
        try:
            error = native().advance(
                ctypes.byref(view),
                bank.a.sink,
                bank.a.bea,
                bank.front.shape[1],
                False,
                1,
            )
        finally:
            bank.stock[protected] += held
        assert not error
    assert np.all(bank.stock >= 0) and bank.stock.sum() == bank.a.stock.sum()
    assert np.all(np.delete(bank.stock[:-1], protected) <= 1)
    assert bank.debit[gate] == int(
        np.count_nonzero(bank.words(gate) == motor_receipt) >= tick
    )


def acquire(width):
    ref, spurs, closer = d["find"]()
    nodes = set.union(set(ref), set(closer), *map(set, d["base"].values()))
    nodes.update(v for _, v in (*spurs, *d["SCIENCE_TURNS"]))
    for _ in range(width):
        nodes |= {v for u in nodes for v in physics["chart"](u)}
    mesh = physics["native_map"](nodes)
    loc = {2 * h + k: 2 * i + k for i, h in enumerate(mesh.names) for k in (0, 1)}
    priority = np.sort(mesh.near, axis=1)
    priority[priority == mesh.sink] = -1
    priority = np.sort(priority, axis=1)
    result = {}
    for key, flight, sides, mask in d["experiments"]():
        if key.startswith("g") and key not in ("g0", "g1", "g3", "g7", "g15"):
            continue
        for tick, dose, block in [(n, 6, False) for n in range(1, 7)] + [
            (3, 2, False),
            (2, 6, True),
        ]:
            for rev in (False, True):
                stock = np.zeros_like(mesh.stock)
                hand = np.zeros_like(mesh.hand)
                for path in (flight, ref, closer):
                    for u, v in zip(path[1:-1], path[2:]):
                        assert not stock[loc[u]]
                        stock[loc[u]] = 1
                        hand[loc[u]] = physics["chart"](u).index(v)
                for j, (u, v) in enumerate(sides):
                    stock[loc[v]] = 1
                    advance = int(not (mask >> j & 1))
                    hand[loc[u]] = (physics["chart"](u).index(v) + advance) % 3
                    hand[loc[v]] = (physics["chart"](v).index(u) + advance) % 3
                stock[loc[G]] = 0
                stock[loc[M]] = 1 + 3 * dose
                stock[loc[S]] = 4
                hand[loc[S]] = physics["chart"](S).index(closer[1])
                if block:
                    stock[loc[flight[1]]] = 0
                hand[loc[C]] = physics["chart"](C).index(ref[-2])
                order = priority.copy()
                if rev:
                    order[loc[C]] = order[loc[C]][::-1]
                bank = physics["Settlement"](
                    replace(
                        mesh,
                        stock=stock,
                        hand=hand,
                        priority=order,
                        mask=np.zeros_like(mesh.mask),
                    )
                )
                exposure(bank, loc, tick)
                entries = {}
                for i in np.flatnonzero(bank.credit + bank.debit):
                    u = 2 * mesh.names[i // 2] + int(i) % 2
                    words = bank.words(i).tobytes()
                    for k in set(words):
                        if k < 3:
                            assert mesh.near[i, k] == loc[physics["chart"](u)[k]]
                    entries[str(u)] = words.hex()
                assert bank.stock[mesh.sink] == 0
                result[f"{key}/{tick}/{dose}/{int(block)}/{int(rev)}"] = entries
    return result


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    data = acquire(2)
    assert data == acquire(3)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / "clock.json.gz"
    if sys.argv[1:]:
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw
    print(len(data), "native clock trials at both collar widths")
