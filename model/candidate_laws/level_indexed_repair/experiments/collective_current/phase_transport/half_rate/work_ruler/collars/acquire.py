"""Settle the same finite survey purchases on nested, physical Level 202 charts."""

import argparse
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys
from types import SimpleNamespace

import numpy as np

HERE = Path(__file__).resolve().parent
RIG = run_path(str(HERE.parents[1] / "apparatus.py"))
LAB = RIG["LAB"]
REGION = LAB["discs"]["region"]
GRID = REGION["grid"]
LAW = GRID["LAW"]
sys.path.insert(0, str(LAW))
from engine import totals

OBSERVERS = (65266, 65180, 64128)


def exposure(radius, doses=(96, 192), *, collect=None):
    assert radius >= 25 and all(type(n) is int and n > 0 for n in doses)
    assert len(set(doses)) == len(doses)
    disc, xy, offset = LAB["chart"](202, 0)
    distance = REGION["region"](disc.home, radius)
    physical = sorted(distance)
    index = {h: i for i, h in enumerate(physical)}
    sink = 2 * len(index)
    order = np.asarray([distance[h] for h in physical])
    work = np.asarray([not GRID["drains"](202, 2 * h) for h in physical])
    stock = np.r_[np.repeat(work, 2), False].astype(np.int32)
    hand = np.zeros(sink + 1, dtype=np.int32)
    links = np.full((sink + 1, 3), sink, dtype=np.int32)
    edge = np.zeros_like(links, dtype=bool)
    for i, h in enumerate(physical):
        if not work[i]:
            continue
        for door, v in enumerate(REGION["neighbours"](h)):
            j = index.get(v)
            if j is None:
                edge[2 * i : 2 * i + 2, door] = True
            elif work[j]:
                links[2 * i, door], links[2 * i + 1, door] = 2 * j + 1, 2 * j
    for h, (_, y) in xy.items():
        parity = disc.distance[h] % 2
        u = 2 * index[h] + parity
        assert stock[u] == 1
        ready, count = RIG["TABLE"][parity][y % 4]
        hand[u] = (ready - offset[h]) % 3
        if not parity:
            stock[u] += count
    # Rows are ordered by the physical register name, independent of
    # where a collar ends. Include both ends of every buyer's local payments.
    old = json.loads(gzip.decompress((HERE.parent / "books202-0.json.gz").read_bytes()))
    row = old["off/off/off"]
    assert tuple(row["centres"]) == OBSERVERS
    roster = sorted(map(int, row["chart"]))
    members = [2 * index[u // 2] + u % 2 for u in roster]
    for name, u in zip(roster, members, strict=True):
        signed = [2 * physical[v // 2] + v % 2 for v in links[u]]
        assert signed == row["chart"][str(name)][0]
    opening = SimpleNamespace(near=links, hand=hand, sink=sink)
    original_excess = int(stock.sum() - work.sum() * 2)
    result = {}
    for dose, buyer in [(0, None)] + [(n, u) for n in doses for u in OBSERVERS]:
        opening.stock = stock.copy()
        if buyer is not None:
            opening.stock[2 * index[buyer // 2] + buyer % 2] += dose
        end, end_hand, paid = totals(opening)
        spent = paid[:-1].reshape(len(physical), 2, 3).sum(axis=(1, 2))
        artificial = int(paid[edge].sum())
        actual = int(paid[(links == sink) & ~edge].sum())
        assert int(end[sink]) == original_excess + dose == artificial + actual
        assert np.array_equal(end[:-1], np.repeat(work, 2))
        assert np.array_equal(end_hand[:-1], (hand[:-1] + paid[:-1].sum(axis=1)) % 3)
        key = f"{buyer}/{dose}"
        if collect is not None:
            collect(physical, opening, paid, roster, key)
        result[key] = {
            "issues": paid[members].tolist(),
            "lastFiredShell": int(order[spent > 0].max()),
            "artificial": artificial,
            "natural": actual,
            "payments": int(spent.sum()),
        }
    return {
        "radius": radius,
        "homes": len(physical),
        "roster": roster,
        "chart": {u: row["chart"][str(u)][0] for u in roster},
        "runs": result,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("radii", type=int, nargs="+")
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    for radius in args.radii:
        answer = exposure(radius)
        data = json.dumps(answer, sort_keys=True, separators=(",", ":")).encode()
        file = HERE / f"r{radius}.json.gz"
        if args.record and not file.exists():
            file.write_bytes(gzip.compress(data, mtime=0))
        if file.exists():
            assert gzip.decompress(file.read_bytes()) == data
        print(
            radius,
            [
                (k, r["lastFiredShell"], r["artificial"], r["payments"])
                for k, r in answer["runs"].items()
            ],
            flush=True,
        )
