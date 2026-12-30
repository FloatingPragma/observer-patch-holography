"""Keep ordinary chronological journals at both ends of the buyers' transfers."""

import gzip
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
ACQUIRE = run_path(str(HERE / "acquire.py"))
from engine import Settlement
from opening import Opening


def collect(physical, opening, angular, roster, key):
    # At a working register starting with at least one unit, any receipt forces
    # an issue by clearance. With zero absolute issues its journal is empty.
    # Retain all issuing homes, the enrolled observers, and actual clocks 0,3.
    fired = angular[:-1].reshape(-1, 2, 3).any(axis=(1, 2))
    reached = {h for h, f in zip(physical, fired, strict=True) if f} | {
        u // 2 for u in roster
    }
    guarded = reached.union(
        v for h in reached for v in ACQUIRE["REGION"]["neighbours"](h)
    )
    homes = [0, 3] + sorted(guarded.difference((0, 3)))
    index = {h: i for i, h in enumerate(homes)}
    old = {h: i for i, h in enumerate(physical)}
    n = 2 * len(homes)
    near = np.full((n + 1, 3), n, dtype=np.int32)
    stock = np.ones(n + 1, dtype=np.int32)
    stock[-1] = 0
    hand = np.zeros(n + 1, dtype=np.int32)
    exact = np.zeros_like(near, dtype=np.int64)
    for h in homes:
        if h not in old:
            assert h in (0, 3)
            continue
        for lane in (0, 1):
            u, i = 2 * index[h] + lane, 2 * old[h] + lane
            stock[u], hand[u] = opening.stock[i], opening.hand[i]
            exact[u] = angular[i]
            for k, j in enumerate(opening.near[i]):
                if j != opening.sink:
                    v = physical[j // 2]
                    if v in index:
                        near[u, k] = 2 * index[v] + j % 2
                    else:
                        assert angular[i, k] == 0
    priority = np.sort(near, axis=1)
    priority[priority == n] = -1
    active = np.r_[
        np.repeat([not ACQUIRE["GRID"]["drains"](202, 2 * h) for h in homes], 2), False
    ]
    a = Opening(
        202,
        1,
        0,
        homes,
        [],
        3,
        near,
        n,
        stock,
        hand,
        active,
        np.zeros(n + 1, np.uint8),
        priority,
        None,
    )
    bank = Settlement(a).advance()
    assert np.array_equal(bank.sent, exact)
    rows = {}
    for u in roster:
        i = 2 * index[u // 2] + u % 2
        payers = [
            None if j < 0 else int(2 * homes[j // 2] + j % 2) for j in priority[i]
        ]
        rows[str(u)] = [payers, bank.words(i).tobytes().hex()]
    print(key, len(homes), sum(len(w[1]) // 2 for w in rows.values()), flush=True)
    return rows


if __name__ == "__main__":
    assert __debug__ and set(sys.argv[1:]) <= {"--record"}
    journal = {}

    def save(*args):
        journal[args[-1]] = collect(*args)

    ACQUIRE["exposure"](150, collect=save)
    raw = json.dumps(journal, sort_keys=True, separators=(",", ":")).encode()
    path = HERE / "local_books.json.gz"
    if "--record" in sys.argv and not path.exists():
        path.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(path.read_bytes()) == raw
