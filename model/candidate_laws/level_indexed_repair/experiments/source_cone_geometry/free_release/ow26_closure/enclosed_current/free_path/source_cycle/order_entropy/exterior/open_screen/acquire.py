"""Gather the two orders' native paid words on the unmodified screen graph."""

from collections import deque
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parents[2] / "acquire.py"))["LAB"]
SEEDS = (1477, *range(2026, 2043))


def chart(mesh):
    depth = {0: 0}
    queue = deque([0])
    while queue:
        u = queue.popleft()
        for w in mesh.near[u]:
            v = int(w)
            if v != mesh.sink and v not in depth:
                depth[v] = depth[u] + 1
                queue.append(v)
    return depth


def acquire(level, seed, enrolled):
    mesh = LAB["prepare"](level, seed=seed)
    depth = chart(mesh)
    target = int(mesh.near[0, 1])
    assert target == mesh.bea
    rosters = {u for u, d in depth.items() if d <= 5}

    def pay(old, u):
        before = old.credit + old.debit
        after = LAB["reserve"](old, {u: 1})
        LAB["advance_reserved"](after, {u: 1})
        assert after.settled and not after.remaining and not after.mask.any()
        changed = np.flatnonzero(before != after.credit + after.debit)
        words = {int(v): after.words(v)[before[v] :].tobytes().hex() for v in changed}
        rosters.update(words)
        return after, dict(
            words=words, loss=int(after.stock[mesh.sink] - old.stock[mesh.sink])
        )

    panels = {}
    for width in (1, 2, 3):
        stock = np.zeros_like(mesh.stock)
        stock[[u for u, d in depth.items() if d <= width]] = 1
        bank = LAB["Settlement"](
            replace(mesh, stock=stock, mask=np.zeros_like(mesh.mask))
        ).advance()
        cases = []
        for i in range(6):
            orders = {}
            final = []
            for arm, a, b in (("early", 0, target), ("late", target, 0)):
                mid, x = pay(bank, a)
                end, y = pay(mid, b)
                orders[arm] = [x, y]
                final.append(end)
                if arm == "early":
                    next_bank = mid
            for prop in ("stock", "hand", "credit", "debit", "sent"):
                assert np.array_equal(getattr(final[0], prop), getattr(final[1], prop))
            cases.append(orders)
            bank = next_bank
        panels[width] = cases
    max_depth = max(depth[u] for u in rosters)
    covered = {u for u, d in depth.items() if d <= max_depth}
    for u in covered:
        r = [
            mesh.near[u].tolist(),
            mesh.priority[u].tolist(),
            depth[u],
            str(2 * mesh.names[u // 2] + u % 2),
        ]
        assert u not in enrolled or enrolled[u] == r
        enrolled[u] = r
    return panels, dict(sink=int(mesh.sink), target=target)


def main():
    data = {}
    for level in (2, 202):
        enrolled, panels = {}, {}
        for seed in SEEDS:
            panels[seed], meta = acquire(level, seed, enrolled)
        data[level] = dict(**meta, panels=panels, roster=enrolled)
        print("Native level", level, "done", flush=True)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    f = HERE / "books.json.gz"
    if sys.argv[1:]:
        with f.open("xb") as writer:
            writer.write(gzip.compress(raw, mtime=0))
    assert raw == gzip.decompress(f.read_bytes())
    print("Verified 648 paired exposures on the original screen apertures.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    main()
