"""Acquire both directions on the six inside edges with the existing readers."""

from concurrent.futures import ProcessPoolExecutor
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from native import (  # noqa: E402
    ARMS, COUNT, PANELS, Settlement, change, listen_at, mount, trace,
)


def inside(a, path, pilots, arm):
    b = replace(a, hand=a.hand.copy(), stock=a.stock.copy())
    change(b, path, arm)
    readers = path + pilots
    ordinary = Settlement(b).advance()
    assert ordinary.settled
    books = [ordinary.words(u).tobytes() for u in readers]
    even, odd = path[::2], path[1::2]
    to_odd, to_even = trace(ordinary, even, odd), trace(ordinary, odd, even)
    reports = [[None, None] for _ in path]
    for i, u in enumerate(even):
        for direction in (1, -1):
            j = (2*i + direction) % 6
            v = path[j]
            mesh, ids = listen_at(b, u, v)
            for reverse in (False, True):
                pair = Settlement(mesh).advance(reverse=reverse)
                assert pair.settled and min(pair.credit[ids[u]], pair.credit[ids[v]]) >= COUNT
                assert all(pair.words(ids[w]).tobytes() == s
                           for w, s in zip(readers, books, strict=True))
                assert pair.front[1, :COUNT].tolist() == to_odd[j//2][i]
                assert pair.front[0, :COUNT].tolist() == to_even[i][j//2]
            reports[2*i][int(direction < 0)] = to_odd[j//2][i]
            reports[j][int(direction > 0)] = to_even[i][j//2]
    return reports


def panel(args):
    level, origin, seed, phase, reverse = args
    a, path, pilots, _ = mount(level, origin, phase, reverse, seed=seed)
    data = {arm: inside(a, path, pilots, arm) for arm in ARMS}
    print(args, flush=True)
    return dict(level=level, seed=seed, phase=phase, reverse=reverse, sites=path, arms=data)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    settings = [(*p, phase, rev) for p in PANELS for phase in range(3)
                for rev in (False, True)]
    with ProcessPoolExecutor(max_workers=3) as pool:
        rows = list(pool.map(panel, settings))
    file = HERE / "inside.json.gz"
    if sys.argv[1:] == ["--write"]:
        file.write_bytes(gzip.compress(json.dumps(rows).encode(), mtime=0))
    else:
        assert rows == json.loads(gzip.decompress(file.read_bytes()))
        print("All six instruments agree with the traced receipts.")
