"""Acquire first-exit science books on three physical boundaries of the same ring."""

from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = runpy.run_path(str(HERE.parents[1] / "joint/exit_charge/acquire.py"))
S, RING, RIM = (LAB[k] for k in ("sphere", "RING", "RIM"))
MOUNTS = {"near": (), "far": tuple(range(6)), "one": (0,)}


def acquire(width, mounts=MOUNTS):
    mesh, ids, _ = LAB["apparatus"](width)
    # All twelve farther exits really are separate working neighbours.
    outer = [v for a, b in zip(RING, RIM, strict=True) for v in S.chart(b) if v != a]
    sites = [*RING, *RIM, *outer]
    assert len(set(sites)) == 24 and all(not S.drain(u // 2) for u in sites)
    names = {i: u for u, i in ids.items()}
    chart = {
        u: [list(S.chart(u)), [names[v] for v in mesh.priority[ids[u]] if v >= 0]]
        for u in sites
    }
    for u in sites:
        assert all(
            mesh.near[ids[u], k] == (mesh.sink if S.drain(v // 2) else ids[v])
            for k, v in enumerate(chart[u][0])
        )
    initial = []
    for a, b in zip(RING, RIM, strict=True):
        initial.append((S.chart(a).index(b) + 1) % 3)
    for b, v in zip(RIM, outer[::2], strict=True):
        initial.append((S.chart(b).index(v) + 1) % 3)
    return run_campaign(S.Settlement, mesh, ids, sites, chart, initial, mounts)


def run_campaign(settlement, mesh, ids, sites, chart, initial, mounts=MOUNTS):
    groups = {}
    for mount, selected in mounts.items():
        active = [*sites[:6], *(sites[6 + i] for i in selected)]
        for src in range(6):
            hands = np.zeros_like(mesh.hand)
            hands[[ids[u] for u in sites[:12]]] = initial
            stock = np.zeros_like(mesh.stock)
            stock[[ids[u] for u in active]] = 1
            quiet = settlement(replace(mesh, hand=hands, stock=stock)).advance()
            assert quiet.settled and not len(quiet.tape)
            launch_stock = stock.copy()
            launch_stock[ids[sites[src]]] += 1
            opening = tuple(hands[ids[u]] for u in active)
            seen = set()
            shots = []
            while True:
                current = tuple(hands[ids[u]] for u in active)
                if current in seen:
                    assert current == opening
                    break
                seen.add(current)
                bank = settlement(
                    replace(mesh, hand=hands, stock=launch_stock)
                ).advance()
                assert bank.settled
                words = [bank.words(ids[u]).tobytes() for u in sites]
                assert sum(map(len, words)) == len(bank.tape)
                shots.append({i: w.hex() for i, w in enumerate(words) if w})
                for i, u in enumerate(sites):
                    payouts = sum(b < 3 for b in words[i])
                    if u not in active:
                        assert payouts == 0
                    hands[ids[u]] = (int(hands[ids[u]]) + payouts) % 3
            groups[f"{mount}/{src}"] = shots
    return dict(sites=sites, chart=chart, initial=initial, groups=groups)


def write_or_check(name, data, record):
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    archive = HERE / name
    if record and not archive.exists():
        with archive.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(archive.read_bytes()) == raw


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire(4)
    assert data == acquire(6)
    write_or_check("books.json.gz", data, bool(sys.argv[1:]))
    print("All three boundary mounts reproduce on physical collars four and six.")
