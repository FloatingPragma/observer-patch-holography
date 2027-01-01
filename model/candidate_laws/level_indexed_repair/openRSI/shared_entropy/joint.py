"""Test the exit contrast with identical observations on every smaller coalition."""

from collections import Counter, defaultdict
from gzip import compress, decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
E = run_path(str(HERE / "exits.py"))
M, A, F, V, D, Q = (E[k] for k in ("M", "A", "F", "V", "D", "Q"))
DIGEST = "1dc5ae0d4607453d941169d1aeb0216ffe278975bbcd6110da60015f92ae3f5d"


def triple(t, k, l, sign, bits):
    x = bits[k] ^ l
    y = x ^ t ^ (k if not sign else int(sign > 0))
    pair = (7, 0) if x else (0, 7)
    return (33, *pair) if y else (*pair, 33)


def plans():
    # Reserve eight trips in a doubled circuit. Each has the same endpoints
    # for every assignment to the bits.
    graph = defaultdict(list)
    reserved = Counter()
    for coords in product((0, 1), repeat=3):
        t, k, l = coords
        s = end = (2*t, 2, 0, 0)
        for u in triple(*coords, 0, (0, 0)):
            reserved[end, u] += 1
            end = M[end][u]
        assert end == (2, 1, 2, t)
        graph[s].append((end, coords))
    assert max(reserved.values()) <= 2
    for s in sorted(V["OPENINGS"]):
        for u in E["SITES"]:
            graph[s].extend([(M[s][u], (u,))]*(2-reserved[s, u]))
    stack, arcs, tour = [E["START"]], [], []
    while stack:
        if graph[stack[-1]]:
            t, block = graph[stack[-1]].pop()
            stack.append(t)
            arcs.append(block)
        else:
            stack.pop()
            if arcs:
                tour.append(arcs.pop())
    assert not any(graph.values())
    for sign, bits in product((0, 1, -1), product((0, 1), repeat=2)):
        yield sign, bits, [u for block in reversed(tour) for u in (
            triple(*block, sign, bits) if len(block) == 3 else block)]


def measure(hub, leaf):
    # Compare by ordinal on 0 -> 33. Door 0 of 0 pays 33. At 33 the
    # collection doors are 0,1. Door 2 pays back and is excluded.
    start = [sender is None for sender, d in hub if d == 0]
    door = [d for sender, d in leaf if sender == 0]
    return Counter(d for first, d in zip(start, door, strict=True) if first and d != 2)


def check():
    archive = HERE / "joint.json.gz"
    if sys.argv[1:]:
        bank = run_path(str(E["EX"] / "acquire.py"))["BANK"]
        data = [bank["acquire"]([*bank["F"]["WARM"], *seq, *seq]) for _, _, seq in plans()]
        buf = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
        print(sha256(buf).hexdigest(), flush=True)
        if sys.argv[1:] == ["--record"] and not archive.exists():
            with archive.open("xb") as f:
                f.write(compress(buf, mtime=0))
        assert buf == decompress(archive.read_bytes())

    raw = decompress(archive.read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    books = {}
    delta = dict(zip(E["PATHS"], E["directions"]()[0]))
    for (sign, bits, seq), bank in zip(plans(), json.loads(raw), strict=True):
        rows = A["native"](bank, seq)
        assert len(rows) == len(seq) == 432
        if not sign:
            assert set(Counter((s, u) for s, u, _ in rows).values()) == {2}
        h = Counter(p for _, _, p in rows)
        ref = Counter({p: 2*m for p, m in Q.items()})
        assert h == Counter({p: w+sign*delta[p] for p, w in ref.items()})
        assert min(h.values()) > 0
        assert D["margins"](h) == D["margins"](ref)
        assert V["geometry"](h) == V["geometry"](ref)
        assert F["totals"](h) == F["totals"](ref)
        b = books[sign, bits] = A["books"](rows)
        assert measure(b[0], b[33]) == {0: 12-sign, 1: 12+sign}
    assert len(books) == 12
    for omit in (0, 33):
        def law(sign):
            return Counter(tuple(b[u] for u in E["SITES"] if u != omit)
                           for (s, _), b in books.items() if s == sign)
        assert law(0) == law(1) == law(-1) and len(law(0)) == 4
    assert all(len({b[u] for b in books.values()}) == 1 for u in (7, 65))
    assert len({(b[0], b[33]) for b in books.values()}) == 12
    print("12 double circuits. The joint reading distinguishes all three arms.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"], ["--acquire"]):
        raise SystemExit("Enable assertions. --record creates only a missing archive.")
    check()
