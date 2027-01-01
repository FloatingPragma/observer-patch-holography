"""Equal work, different correlations between the grant and its exit."""

from collections import Counter, defaultdict
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
EX = HERE.parents[1] / (
    "experiments/source_cone_geometry/free_release/ow26_closure/enclosed_current/"
    "free_path/source_cycle/order_entropy/region/recurrent/clocked_sky/"
    "boundary_capacity/area_reading/survey_geometry/modular_cost"
)
F = run_path(str(EX / "forward.py"))
A, D, V, Q, M, R, START = (F[k] for k in ("A", "D", "V", "Q", "MOVE", "ROUTES", "START"))
SITES = tuple(F["PANEL"]["sites"])
PATHS = sorted(Q)
DIGEST = "ec881dfc8eb2312969cbfe6666b5ea7a3a1d1d99880d38ed4f4e0d9cc592491b"


def directions():
    # In order of the three possible terminal leaves C. At the first outlet
    # subtract from a direct and a five-issue path, add to the other two.
    output = []
    for c, i, j in ((33, 7, 65), (65, 33, 7), (7, 65, 33)):
        arms = {(0, c): -1, (0, j, 0, c): 1, (i, 0, c): 1, (i, 0, j, 0, c): -1}
        outlets = [k for k, u in enumerate(F["PANEL"]["doors"][str(c)]) if u != 0]
        row = []
        for path in PATHS:
            sign = arms.get(tuple(u for u, _ in path), 0)
            row.append(sign if path[-1] == (c, outlets[0]) else -sign)
        assert row.count(1) == row.count(-1) == 4
        output.append(row)
    return output


def plans():
    # For each of four openings reserve the two orders of the same pair.
    graph = defaultdict(list)
    reserved = set()
    for i in (0, 2):
        for j in (0, 1):
            s = i, 2, j, 0
            ab = (0, 7) if i//2 == j else (7, 0)
            for sign, (a, b) in ((1, ab), (-1, ab[::-1])):
                t = M[M[s][a]][b]
                assert t == M[M[s][b]][a]
                graph[s].append((t, (a, b), sign))
                for edge in ((s, a), (M[s][a], b)):
                    assert edge not in reserved
                    reserved.add(edge)
    for s in sorted(V["OPENINGS"]):
        for u in SITES:
            if (s, u) not in reserved:
                graph[s].append((M[s][u], (u,), 0))
    stack, arcs, tour = [START], [], []
    while stack:
        if graph[stack[-1]]:
            t, block, mark = graph[stack[-1]].pop()
            stack.append(t)
            arcs.append((block, mark))
        else:
            stack.pop()
            if arcs:
                tour.append(arcs.pop())
    assert not any(graph.values())
    for sign in (0, 1, -1):
        yield sign, [u for block, mark in reversed(tour)
                     for u in (block[::-1] if mark == sign else block)]


def acquire():
    bank = run_path(str(EX / "acquire.py"))["BANK"]
    data = [bank["acquire"]([*bank["F"]["WARM"], *seq, *seq]) for _, seq in plans()]
    return json.dumps(data, sort_keys=True, separators=(",", ":")).encode()


def check():
    path = HERE / "exits.json.gz"
    if sys.argv[1:]:
        buf = acquire()
        print(sha256(buf).hexdigest(), flush=True)
        if sys.argv[1:] == ["--record"] and not path.exists():
            with path.open("xb") as f:
                f.write(compress(buf, mtime=0))
        assert buf == decompress(path.read_bytes())
    raw = decompress(path.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    books = {}
    delta = directions()[0]
    for (sign, seq), bank in zip(plans(), json.loads(raw), strict=True):
        # This matches all tickets before checking the lab cuts. Each circuit
        # is repeated, giving 108 hub receipts and 54 at each leaf per copy.
        rows = A["native"](bank, seq)
        assert len(rows) == len(seq) == 216 and rows[0][0] == START
        if sign == 0:
            assert len({(s, u) for s, u, _ in rows}) == 216
        h = Counter(p for _, _, p in rows)
        assert h == Counter({p: Q[p]+sign*x for p, x in zip(PATHS, delta)})
        assert D["margins"](h) == D["margins"](Q)
        assert V["geometry"](h) == V["geometry"](Q)
        assert F["totals"](h) == F["totals"](Q)
        books[sign] = A["books"](rows)
        print("Arm", sign, "changed bins", [h[p] for p, x in zip(PATHS, delta) if x])
    for c in SITES[1:]:
        assert books[0][c] == books[1][c] == books[-1][c]
    assert len({books[k][0] for k in books}) == 3


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--acquire"]):
        raise SystemExit("Enable assertions. --record creates only a missing archive.")
    check()
