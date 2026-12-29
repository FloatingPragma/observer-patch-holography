"""Collect complete native local orders and a changed-priority circuit control."""

from collections import deque
from dataclasses import replace
from pathlib import Path
import gzip
import json
import sys

HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if (p / "SPEC.md").is_file())
sys.path.insert(0, str(LAW))


def circuit(mesh):
    """Choose the first active even sender incident on a cycle, using port order."""
    for origin in range(0, mesh.sink, 2):
        if not mesh.active[origin]:
            continue
        for first in map(int, mesh.near[origin]):
            if first == mesh.sink:
                continue
            queue = deque([[first]])
            visited = {first}
            while queue:
                path = queue.popleft()
                for neighbour in map(int, mesh.near[path[-1]]):
                    if neighbour == origin:
                        if len(path) > 1:
                            return [origin, *path]
                    elif neighbour != mesh.sink and neighbour not in visited:
                        visited.add(neighbour)
                        queue.append([*path, neighbour])
    raise ValueError("No working circuit")


def collect(mesh):
    from engine import Settlement

    b = Settlement(mesh).advance()
    assert b.settled
    sites = [i for i in range(mesh.sink) if mesh.active[i]]
    return {
        "doors": {i: [int(j) for j in mesh.near[i]] for i in sites},
        "listen": {i: [int(j) for j in mesh.priority[i]] for i in sites},
        "books": {i: b.words(i).tobytes().hex() for i in sites},
        "sink": mesh.sink,
    }


def acquire():
    from opening import prepare

    runs = {}
    for level in (0, 1, 202):
        for reverse in (False, True):
            mesh = prepare(level, reverse_priority=reverse)
            runs[f"{level}/{int(reverse)}"] = collect(mesh)
    base = prepare(1, stock=1)
    ring = circuit(base)
    assert len(ring) >= 4 and len(ring) % 2 == 0
    stock = base.stock.copy()
    hand = base.hand.copy()
    changed = base.priority.copy()
    for i in range(0, len(ring), 2):
        payer, ahead = ring[i : i + 2]
        prior = ring[i - 1]
        after = ring[(i + 2) % len(ring)]
        stock[payer] += 3
        hand[payer] = list(base.near[payer]).index(prior)
        rest = [j for j in changed[ahead] if j not in (payer, after)]
        changed[ahead] = [payer, after, *rest]
    for name, priority in (("ordinary", base.priority), ("cyclic", changed)):
        runs[name] = collect(replace(base, stock=stock, hand=hand, priority=priority))
    return {"runs": runs, "ring": ring}


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    data = acquire()
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "books.json.gz"
    if sys.argv[1:]:
        with dest.open("xb") as out:
            out.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print("All eight complete journals reproduced; registered ring", data["ring"])
