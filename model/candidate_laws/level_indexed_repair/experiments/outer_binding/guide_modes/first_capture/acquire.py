"""Run the longest and single-door control preparations on the native law."""
from dataclasses import replace
import json
from pathlib import Path
from runpy import run_path

import numpy as np

HERE = Path(__file__).resolve().parent
proof = run_path(str(HERE / "read.py"))
base = run_path(str(HERE.parent / "acquire.py"))


def acquire():
    books = {}
    for level in (3, 202):
        mesh = base["prepare"](level, placement=1)
        data = proof["source_data"](level)
        sites = data["sites"]
        ids = {u: i for i, u in enumerate(sites)}
        doors = [pair[0] for pair in data["chart"]]
        for r in (0, 3, 4, 6):
            workers = proof["working"](data, r)
            for u in workers:
                assert [ids[int(v)] for v in mesh.near[sites[u]]] == doors[u]
            _, word = proof["longest"](doors, workers)
            start = word[0][0]
            stock = np.zeros_like(mesh.stock)
            stock[[sites[u] for u in workers]] = 1
            stock[sites[start]] += 1
            initial = np.zeros_like(mesh.hand)
            for u, k in reversed(word):
                initial[sites[u]] = k
            for label in ("longest", "outward"):
                hand = initial.copy()
                if label == "outward":
                    hand[sites[start]] = next(k for k, v in enumerate(doors[start]) if v not in workers)
                bank = base["Settlement"](replace(mesh, stock=stock, hand=hand, mask=np.zeros_like(mesh.mask))).advance()
                assert bank.settled and max(bank.stock) == 1 and not bank.stock[mesh.sink]
                assert bank.stock.sum() == stock.sum()
                active = np.flatnonzero(bank.credit + bank.debit)
                books[f"{level}/{r}/{label}"] = [[ids[int(u)], bank.words(u).tobytes().hex()] for u in active]
    return books


if __name__ == "__main__":
    recorded = json.loads((HERE / "tickets.json").read_text())
    if acquire() != recorded:
        raise SystemExit("Fresh native books differ from the archived tickets.")
    print("All 16 native acquisitions reproduced.")
