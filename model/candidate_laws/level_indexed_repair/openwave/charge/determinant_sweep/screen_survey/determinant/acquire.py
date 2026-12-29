"""Read complete ordinary single-grant flights on the specified contour combinations."""

from collections import Counter
from dataclasses import replace
import gzip
from itertools import pairwise, product
import json
from pathlib import Path
from runpy import run_path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "based.py"))
K = (0, 8, 11, 9, 32, 36, 22, 2, 3)


def orient(r, s):
    return list(r) if s == 1 else [r[0], *r[:0:-1]]


def registers(homes, lane):
    return [2 * h + (lane ^ (i % 2)) for i, h in enumerate([*homes, 0])]


def initial(near, path):
    first = {}
    next_door = {}
    mismatch = None
    for n, (u, v) in enumerate(pairwise(path)):
        k = near[u].index(v)
        first.setdefault(u, k)
        if u in next_door and k != next_door[u] and mismatch is None:
            mismatch = n
        next_door[u] = (k + 1) % 3
    return first, mismatch


def run(mesh, near, path, control=None):
    first, _ = initial(near, path)
    ready = np.zeros_like(mesh.hand)
    stock = np.zeros_like(mesh.stock)
    mask = np.zeros_like(mesh.mask)
    lane = path[0]
    for u, k in first.items():
        ready[u] = k
        stock[u] = 1
    stock[lane] += 1
    mask[lane] = 1 << lane
    if control == "turn":
        ready[lane] = (ready[lane] + 1) % 3
    elif isinstance(control, int):
        assert path[control] not in path[:control]
        stock[path[control]] = 0
    b = BASE["Settlement"](replace(mesh, hand=ready, stock=stock, mask=mask)).advance()
    # Encode the two real book entries for each successive contact, including
    # every payment after the requested return or first divergence.
    u = lane
    pos = Counter()
    sequence = bytearray()
    while pos[u] < b.debit[u] + b.credit[u]:
        word = int(b.words(u)[pos[u]])
        pos[u] += 1
        assert word % 8 < 3 and word >> 3 == 1 << lane
        v = near[u][word % 8]
        if v == mesh.sink:
            sequence.extend((word, 255))
            break
        receipt = int(b.words(v)[pos[v]])
        pos[v] += 1
        assert (
            3 <= receipt % 8 < 6
            and receipt >> 3 == 1 << lane
            and b.priority[v, receipt % 8 - 3] == u
        )
        sequence.extend((word, receipt))
        u = v
    assert b.settled and sum(pos.values()) == len(b.tape)
    return sequence.hex()


def acquire(level):
    mesh = BASE["prepare"](level, stock=1)
    (drain,) = np.flatnonzero(~mesh.active[: mesh.sink : 2])
    survey = BASE["Survey"](level, int(drain))
    rings = [r for _, r in survey.based() if r]
    near = mesh.near.tolist()
    data = {}
    held = {}
    standards = {}
    for sh, lane in product((1, -1), (0, 1)):
        H = orient(rings[0], sh)
        standards[f"HH/{sh}/{lane}"] = run(mesh, near, registers(H + H, lane))
        if level == 1 and sh == 1:
            standards[f"HK/{lane}"] = run(mesh, near, registers(H + list(K), lane))
    for n, r in enumerate(rings):
        if len(r) % 2:
            continue
        for st, lane in product((1, -1), (0, 1)):
            T = orient(r, st)
            standards[f"T/{n}/{st}/{lane}"] = run(mesh, near, registers(T, lane))
            for sh in (1, -1):
                H = orient(rings[0], sh)
                wanted = registers(H + T + H, lane)
                key = f"HH/{n}/{sh}/{st}/{lane}"
                data[key] = run(mesh, near, wanted)
                if (n, sh, st, lane) == ({1: 24, 2: 81}[level], 1, 1, 0):
                    held[key] = {
                        "turn": run(mesh, near, wanted, "turn"),
                        "blocked": run(mesh, near, wanted, 1),
                        "block_at": 1,
                    }
                if level == 1 and sh == 1:
                    wanted = registers(H + T + list(K), lane)
                    if initial(near, wanted)[1] is None:
                        key = f"HK/{n}/{sh}/{st}/{lane}"
                        data[key] = run(mesh, near, wanted)
                        if n == 2 and lane == 0:
                            at = next(
                                i
                                for i in range(len(H) + len(T) + 1, len(wanted) - 1)
                                if wanted[i] not in wanted[:i]
                            )
                            held[key] = {
                                "turn": run(mesh, near, wanted, "turn"),
                                "blocked": run(mesh, near, wanted, at),
                                "block_at": at,
                            }
    return dict(
        drain=int(drain),
        sink=mesh.sink,
        near=near[: mesh.sink],
        priority=mesh.priority[: mesh.sink].tolist(),
        science=data,
        standards=standards,
        controls=held,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    record = {str(level): acquire(level) for level in (1, 2)}
    raw = json.dumps(record, sort_keys=True, separators=(",", ":")).encode()
    dst = HERE / "books.json.gz"
    if sys.argv[1:] and not dst.exists():
        with dst.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dst.read_bytes()) == raw
    print(
        "Reproduced all same-reference releases, controls and successful connector shots on both spheres."
    )
