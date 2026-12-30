"""What the reversed order of first deliveries determines about directed durations."""

from hashlib import sha256
import json
import lzma
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
ORDER = run_path(str(HERE / "order.py"))
LAB = ORDER["LAB"]
EDGE = LAB["EDGE"]
FILE = HERE / "span.json.xz"


def rings(sites):
    """Enumerate simple circuits once, starting at their least station."""
    def extend(path):
        near = sites[path[-1]][0]
        if len(path) == 8:
            if path[0] in near and path[1] < path[-1]:
                yield path
            return
        for v in sorted(near):
            if v in sites and v > path[0] and v not in path:
                yield from extend(path + (v,))

    return [ring for h in sorted(sites) for ring in extend((h,))]


def split(paths, edges):
    """Odd minors certify independence over the reals."""
    index = {e: k for k, e in enumerate(sorted(edges))}
    pivots = {}
    basis, check = [], []
    for path in paths:
        row = sum(1 << index[EDGE(x, y)] for x, y in zip(path, path[1:] + path[:1]))
        while row:
            i = row.bit_length() - 1
            if i not in pivots:
                basis.append(path)
                pivots[i] = row
                break
            row ^= pivots[i]
        else:
            check.append(path)
    return basis, check


def predicted(ring, h, near, order, bits):
    """Forecast the first ring issues and receipts, including slots and marks."""
    sources = [v for v in ring if v % 2 == 0]
    own = {v: bits & (1 << k) for k, v in enumerate(sources)}
    plus, minus = ORDER["neighbours"](ring.index(h), ring)
    launch = [plus, minus] if order == "reversed" else [minus, plus]
    hands = [(near.index(launch[0]) + k) % 3 for k in range(3)]
    def payload(v):
        if v in own:
            return own[v]
        u, w = ORDER["neighbours"](ring.index(v), ring)
        return own[u] | own[w]

    sends = [(k, 8 * payload(h) + slot) for k, slot in enumerate(hands) if near[slot] in launch]
    receive = [plus, minus] if order == "opposed" else [minus, plus]
    receipts = [(k, 8 * payload(v) + 3 + k) for k, v in enumerate(receive)]
    if h in own:
        return sends + [(3 + k, t) for k, t in receipts]
    width = sum(v != 40 for v in near)
    return receipts + [(width + k, t) for k, t in sends]


def compare(sites, path, order, trials):
    assert len(trials) == 16
    hits = 0
    for bits, (prefix, digest) in enumerate(trials):
        assert len(bytes.fromhex(digest)) == 32
        books = {}
        for h, (priority, tape) in zip(path, prefix, strict=True):
            near = sites[h][0]
            assert sorted(priority) == sorted(sites[h][1])
            books[h] = [near, priority, tape]
            for j, t in predicted(path, h, near, order, bits):
                assert bytes.fromhex(tape)[j] == t
                hits += 1
        controls = ORDER["first"](books, order, bits, path)
        for (_, h), (bit, j) in controls.items():
            if bits & bit:
                continue
            off, on = [bytes.fromhex(trials[n][0][path.index(h)][1]) for n in (bits, bits | bit)]
            assert off[:j] == on[:j] and off[j] ^ on[j] == bit * 8
    return hits


def signed(path, values, parity):
    """Keep only the direction whose senders have this parity."""
    result = 0
    for i, (x, y) in enumerate(zip(path, path[1:] + path[:1])):
        leg = (x, y) if x % 2 == parity else (y, x)
        result += (1 if i % 2 else -1) * values[leg]
    return result


def durations(paths, edges):
    directed = edges | {(v, u) for u, v in edges}
    assert len(directed) == 108
    for table in (dict.fromkeys(directed, 1),
                  {(u, v): 1 + u % 7 + v % 11 for u, v in directed}):
        for path in paths:
            assert signed(path, table, 0) == signed(path, table, 1) == 0
    for leg in directed:
        changed = dict.fromkeys(directed, 1)
        changed[leg] += 1
        assert any(signed(p, changed, leg[0] % 2) for p in paths)


def check():
    raw = lzma.decompress(FILE.read_bytes())
    assert sha256(raw).hexdigest() == "90b3292324167cc6d3a38f76a2aee45f52ddac975d26e027212cac86d94eae4d"
    records = json.loads(raw)
    _, sites = next(LAB["openings"]())
    _, edges = LAB["FLIGHT"]["survey"](sites)
    paths = rings(sites)
    base, rest = split(paths, edges)
    assert (len(base), len(rest)) == (17, 19)
    assert len(records) == 72
    data = {(tuple(p), order): trials for p, order, trials in records}
    for group in (base, rest):
        entries = sum(compare(sites, p, order, data[p, order])
                      for p in group for order in ("opposed", "reversed"))
        assert entries == 32 * 16 * 2 * len(group)
        print(len(group), "rings,", entries, "predicted entries")
        if group is base:
            durations(group, edges)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
