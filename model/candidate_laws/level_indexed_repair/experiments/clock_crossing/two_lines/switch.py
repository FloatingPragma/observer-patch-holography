"""Two paths for one omission, switched at register 2119 on a complete sphere."""

import argparse
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path

import numpy as np


HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "feeder.py"))
SOURCES = [2208, 2438, 1344, 1302, 1472]


def trial(gap, reverse, switch):
    a, graph, line, tip, path = F["setup"]("whole", gap, 1)
    assert tip == 1455 and line[7] == 2302 and path[9:12] == [2112, 2119, 2116]
    other = [1470, 1469, 1444, 1347, 1350, 1349, 2114, 2119]
    assert path[3] == other[0] and set(other[1:-1]).isdisjoint(path)
    for i, u in enumerate(other[1:-1], 1):
        a.stock[u] = 4 if u % 2 == 0 else 1
        a.hand[u] = (graph[u].index(other[i-1])+1) % 3
    a.sources = SOURCES
    a.mask[:] = 0
    a.mask[SOURCES] = [1, 2, 4, 8, 16]
    if reverse:
        a.priority[tip] = a.priority[tip][::-1].copy()
    a.hand[2119] = (graph[2119].index(switch)+1) % 3
    original, idx = F["registration"](a, line[7], tip)
    assert all(a.address(u) == original.address(idx[u]) for u in graph)
    run = F["Settlement"](original).advance()
    assert run.settled
    digest = run.fingerprint()
    replay = F["Settlement"](original).advance(reverse=True)
    assert replay.settled and replay.fingerprint() == digest
    route = path[:12] if switch == 2112 else path[:3]+other+[2116]
    roster = sorted(set(SOURCES+graph[tip]+path[:12]+other+[2302]))
    books = {str(u): run.words(idx[u])[:120].tobytes().hex() for u in roster}
    clocks = []
    for side, u in enumerate((2302, tip)):
        words = run.words(idx[u])
        marks = run.front[side, :run.credit[idx[u]]].tolist()
        assert len(marks) == np.count_nonzero((words & 7) >= 3)
        clocks.append(dict(station=u, operations=(words & 7).tobytes().hex(),
                           marks=marks, full=sha256(words.tobytes()).hexdigest()))
    return dict(gap=gap, reverse=reverse, switch=switch, sources=SOURCES,
                digest=digest, path=route, books=books, clocks=clocks)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true", help="create missing archives")
    opts = parser.parse_args()
    rows = [trial(gap, reverse, switch) for gap in (0, 11)
            for reverse in (False, True) for switch in (2112, 2114)]
    raw = json.dumps(rows, sort_keys=True, separators=(",", ":")).encode()
    target = HERE / "switch.json.gz"
    if opts.record and not target.exists():
        with target.open("xb") as f:
            f.write(gzip.compress(raw, mtime=0))
    assert gzip.decompress(target.read_bytes()) == raw
    print(sha256(raw).hexdigest(), target.stat().st_size)
