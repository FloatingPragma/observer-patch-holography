"""Run unheld openings of the level-indexed reference law to settlement."""

from collections import deque
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from engine import Settlement, prepare  # noqa: E402

ROOTS = {3: 2302, 4: 912, 202: 1338}
ARMS = {
    "blank": "",
    "forward": "ab",
    "backward": "cd",
    "both": "abcd",
    "load+": "a",
    "hand+": "b",
    "load-": "c",
    "hand-": "d",
}


def mount(level, origin, phase, reverse=False, *, seed=1477):
    a = prepare(level, seed=seed, stock=1, reverse_priority=reverse)
    a.mask.fill(0)
    a.stock[::2] = 3 * a.active[::2]
    near = a.near.tolist()
    depth, colour = {origin: 0}, {origin: 0}
    queue = deque([origin])
    radius = a.sink
    while queue:
        u = queue.popleft()
        if depth[u] >= radius:
            break
        for door, v in enumerate(near[u]):
            if v == a.sink:
                radius = depth[u]
                break
            c = (colour[u] + door - near[v].index(u)) % 3
            if v in colour and colour[v] != c:
                radius = depth[u]
                break
            if v not in colour:
                colour[v] = c
                depth[v] = depth[u] + 1
                queue.append(v)
    for u, c in colour.items():
        if depth[u] <= radius:
            a.hand[u] = (u % 2 + phase - c) % 3

    path = [origin]
    for j in range(6):
        u = path[-1]
        path.append(near[u][(phase + 2 + j - colour[u]) % 3])
    assert path.pop() == origin and len(set(path)) == 6
    pilots = [next(v for v in near[u] if v not in path) for u in path]
    assert len(set(pilots)) == 6 and a.sink not in pilots
    return a, path, pilots, radius


def change(a, path, arm):
    moves = ARMS[arm]
    if "a" in moves:
        a.stock[path[5]] -= 1
        a.stock[path[0]] += 1
    if "b" in moves:
        a.hand[path[5]] = (a.hand[path[5]] + 1) % 3
    if "c" in moves:
        a.stock[path[2]] -= 1
        a.stock[path[1]] += 1
    if "d" in moves:
        a.hand[path[1]] = (a.hand[path[1]] - 1) % 3


def books(a, readers, reverse):
    run = Settlement(a).advance(reverse=reverse)
    assert run.settled
    return [run.words(u).tobytes().hex() for u in readers]


def panel(level, phase, reverse, replay):
    origin = ROOTS[level]
    a, path, pilots, radius = mount(level, origin, phase, reverse)
    readers = path + pilots
    rows = {}
    for arm in ARMS:
        b, _, _, _ = mount(level, origin, phase, reverse)
        change(b, path, arm)
        rows[arm] = books(b, readers, False)
        if replay:
            assert rows[arm] == books(b, readers, True)
    return dict(
        level=level, phase=phase, reverse=reverse, radius=radius,
        sites=readers, names=[a.address(u) for u in readers],
        doors=a.near[readers].tolist(), slots=a.priority[readers].tolist(),
        arms=rows,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    data = []
    for level in ROOTS:
        for phase in range(3):
            for reverse in (False, True):
                row = panel(level, phase, reverse, True)
                print(level, phase, reverse, row["sites"], flush=True)
                data.append(row)
    file = HERE / "books.json.gz"
    if sys.argv[1:] == ["--write"]:
        file.write_bytes(gzip.compress(json.dumps(data).encode(), mtime=0))
    else:
        assert data == json.loads(gzip.decompress(file.read_bytes()))
        print("All openings match under both traversals.")
