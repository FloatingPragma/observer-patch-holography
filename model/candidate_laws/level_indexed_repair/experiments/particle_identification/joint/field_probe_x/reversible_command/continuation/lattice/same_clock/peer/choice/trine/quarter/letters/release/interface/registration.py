"""Change the registered pair before a trial. Deduce replies from the direct archive."""

from functools import lru_cache
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
C = run_path(str(HERE.parent / "check.py"))
R, Q = C["R"], C["R"]["Q"]


def expose(cell, name, selected, chart, parent, words):
    """Follow just one registered column. Ignore all signs in choosing the route."""
    e = cell[name]
    side = int(name != "eu")
    x = cell["xy"[side]]
    r = parent[x]
    assert e % 2 != r % 2
    # Replay this pair's direct contacts. Its selected outlet forwards
    # exactly once. No path from outside returns to the pair or this outlet.
    incoming = {}
    for h in cell.values():
        for i, b in enumerate(words[h]):
            if b % 8 < 3:
                v = chart[h][0][b % 8]
                assert (h, v) not in incoming
                incoming[h, v] = h, i

    @lru_cache(None)
    def stamp(h, i):
        if i < 0:
            return 0
        a = stamp(h, i - 1)
        k = words[h][i] % 8
        if k < 3:
            return a
        u = chart[h][1][k - 3]
        return a + 1 if h == e else max(a, stamp(*incoming[u, h]))

    # Even if selected, x pays only to r. It receives at most once on the direct run.
    assert len(words[x]) == 2 * int(side == selected)
    assert not words[r] or (
        len(words[r]) == 2 and chart[r][1][words[r][0] % 8 - 3] == x
    )
    if name != "e1" and side == selected:
        return stamp(*incoming[x, r]), ()
    # If the report has not already arrived, issue to each next door.
    # Each visit receives a blind grant one larger than its number of issues.
    # No other station acts in this finite mounted continuation.
    route = ([cell["g"]] if name == "e1" else []) + [cell["uv"[side]], x, r]
    assert len(set(route)) == len(route) and e not in route
    known = {h: stamp(h, len(words[h]) - 1) for h in route[:-1]}
    known[r] = stamp(*incoming[x, r]) if words[r] else 0
    visited = []
    for h, v in zip(route, route[1:]):
        near = chart[h][0]
        sends = [b % 8 for b in words[h] if b % 8 < 3]
        hand = (sends[-1] + 1) % 3 if sends else near.index(parent[h])
        n = 1 + (near.index(v) - hand) % 3
        visited.append((h, n))
        for k in range(n):
            t = near[(hand + k) % 3]
            if t in known:
                known[t] = max(known[t], known[h])
            assert t != r or (h == x and k == n - 1)
    return known[r], tuple(visited)


def audit(lab):
    cells = lab["cells"]
    chart = {int(u): v for u, v in lab["chart"].items()}
    parent = {int(u): v for u, v in lab["parent"].items()}
    costs = {}
    total = 0
    for v, t, q in product(range(8), repeat=3):
        chosen = Q["bits"](q)
        words = {
            int(u): bytes.fromhex(w) for u, w in lab["records"][f"{v}{t}0{q}"].items()
        }
        for i, c in enumerate(cells):
            assert C["sign"](words[c["xy"[chosen[i]]]][0]) == 1 - 2 * (
                ((t ^ (v & q)) >> i) & 1
            )
            for name, first in (("eu", t), ("e0", t ^ v), ("e1", t ^ Q["rotate"](v))):
                reading, visits = expose(c, name, chosen[i], chart, parent, words)
                assert costs.setdefault((i, name, q), visits) == visits
                assert reading == (first >> i) & 1
                total += 1
    print(
        lab["mount"],
        total,
        "deduced writer deliveries, at most",
        max(sum(n for h, n in a) for a in costs.values()),
        "extra payments",
    )


def private_control(lab, messages):
    letters = run_path(str(HERE.parents[1] / "check.py"))
    assert lab["mount"] == messages["mount"]
    j = lab["root"]
    arms = [p[-2] for p in messages["paths"]]
    port = [arms.index(h) for h in lab["chart"][str(j)][1]]
    for v, t in product(range(8), repeat=2):
        trial = messages["rows"][f"{v}{t}0"]
        for key in ("tell", "late"):
            word = bytes.fromhex(trial[key][str(j)])
            _, parity, _ = letters["predict"](word, port)
            assert parity == (key == "tell" and (v & 3) in (1, 2))


def scope():
    values = range(64)
    direct = {m for m in values if all(m & p != p for p in (3, 12, 48))}
    for v, t in product(range(8), repeat=2):
        bits = sum(
            ((t >> i) & 1) << (2 * i) | (((t ^ v) >> i) & 1) << (2 * i + 1)
            for i in range(3)
        )
        for i, m in enumerate((62, 52, 19)):
            assert (bits & m).bit_count() % 2 == ((t ^ Q["rotate"](v)) >> i) & 1
    active = {m ^ b for m in direct for b in (0, 1, 2, 4, 8, 16, 32)}
    all_writers = active | {m ^ b for m in direct for b in (62, 52, 19)}
    assert len(direct) == 27 and len(active) == 54
    assert set(values) - all_writers == {15}
    used = {v for ax in (0, 1, 2, 4, 7, "T") for v, _ in Q["enroll"](ax)}
    assert used == {1, 2, 5, 6, 7}
    print("One selectable writer leaves just A and B split parity hidden.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    raw = decompress((HERE.parents[2] / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == R["DIGEST"]
    letters = run_path(str(HERE.parents[1] / "check.py"))
    control = decompress((HERE.parents[1] / "books.json.gz").read_bytes())
    assert sha256(control).hexdigest() == letters["DIGEST"]
    for lab, messages in zip(json.loads(raw), json.loads(control), strict=True):
        audit(lab)
        private_control(lab, messages)
    scope()
