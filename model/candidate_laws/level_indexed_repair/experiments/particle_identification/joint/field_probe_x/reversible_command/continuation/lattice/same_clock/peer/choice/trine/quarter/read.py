"""Replay local books. Only the buyer's first three incoming marks score a trial."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from math import prod
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
BASE = run_path(str(HERE.parent / "read.py"))
D = BASE["D"]
Q = run_path(str(HERE / "device.py"))
DIGEST = "d2197a34c0aa4febed07d3bba8cfa08a787542accbbf327fa361e84d13c14b32"


def observe(prefix):
    """Return the product without knowing the setting, program or either order."""
    marks = [x // 8 for x in prefix if 3 <= x % 8 <= 5]
    if len(marks) != 3 or any(m not in (3, 5, 7) for m in marks):
        raise ValueError("Three mask receipts needed")
    return prod(-1 if m == 7 else 1 for m in marks)


def delivery(chart, cells, parent, root, config, flip, choices):
    words = {u: bytearray() for u in chart}
    arrivals, used = [], set()
    for c, cfg, side in zip(cells, config, choices, strict=True):
        _, source = BASE["replay"](chart, c, cfg, flip, side)
        for u, w in source.items():
            words[int(u)].extend(bytes.fromhex(w))
        # Free service. Depth only audits delivery order, never elapsed time.
        u = c["xy"[side]]
        depth = side
        while u != root:
            assert u not in used
            used.add(u)
            (byte,) = words[u]
            assert 3 <= byte % 8 <= 5
            payload = byte - byte % 8
            v = parent[u]
            words[u].append(payload + chart[u][0].index(v))
            slot = chart[v][1].index(u)
            depth += 1
            if v == root:
                arrivals.append((depth, slot, payload + 3 + slot, u))
            else:
                assert not words[v]
                words[v].append(payload + 3 + slot)
            u = v

    arrivals.sort()
    assert arrivals[1][0] < arrivals[2][0]
    assert {x[3] for x in arrivals[:2]} == set(chart[root][0][:2])
    merged = 0
    for i, (_, _, incoming, _) in enumerate(arrivals):
        words[root].append(incoming)
        merged |= incoming // 8
        if i == 0:
            continue
        # After receipts two and three, return through doors zero and one.
        u = chart[root][0][i - 1]
        assert parent[u] == root and len(words[u]) == 2
        payload = 8 * merged
        words[root].append(payload + i - 1)
        words[u].append(payload + 3 + chart[u][1].index(root))
        door = (chart[u][0].index(root) + 1) % 3
        end = chart[u][0][door]
        words[u].append(payload + door)
        assert not words[end]
        words[end].append(payload + 3 + chart[end][1].index(u))
    return {str(u): word.hex() for u, word in words.items()}, used


def timing(lab):
    """Compare the two poles by gate records or the buyer's earlier record."""
    prefixes, triples = [], []
    for negative in (False, True):
        prefix, triple = Counter(), Counter()
        for v, first in Q["enroll"](1, negative):
            books = lab["records"][f"{v}{first}14"]
            prefix[books[str(lab["root"])][:6]] += 1
            words = tuple(bytes.fromhex(books[str(c["g"])])[:3] for c in lab["cells"])
            assert all([t % 8 >= 3 for t in w] == [True, False, True] for w in words)
            triple[words] += 1
        for i, j in combinations(range(3), 2):
            counts = Counter()
            for w, n in triple.items():
                counts[w[i], w[j]] += n
            assert len(counts) == 4 and set(counts.values()) == {8}
        assert len(prefix) == 4 and set(prefix.values()) == {8}
        prefixes.append(prefix)
        triples.append(triple)
    assert prefixes[0] == prefixes[1]
    a, b = triples
    assert a.keys() == b.keys() and (a & b).total() == 16


def audit(lab):
    cells, root = lab["cells"], lab["root"]
    chart = {int(u): v for u, v in lab["chart"].items()}
    parent = {int(u): v for u, v in lab["parent"].items()}
    private = {c[k] for c in cells for k in D["template"]()}
    assert len(private) == 39 and private.isdisjoint(parent)
    assert all(c[k] in parent for c in cells for k in ("x", "y"))
    assert parent[root] == chart[root][0][0]
    assert len(set(chart) - private - set(parent)) == 2
    assert len(lab["records"]) == 1024
    used, products, fixed = set(), {}, {}
    for name, config, flip in Q["programs"]():
        v, first = map(int, name[:2])
        readings = []
        for s in range(8):
            books = lab["records"][name + str(s)]
            expected, path = delivery(
                chart, cells, parent, root, config, flip, Q["bits"](s)
            )
            used.update(path)
            assert expected == books
            local = bytes.fromhex(books[str(root)])
            assert [b % 8 >= 3 for b in local] == [True, True, False, True, False]
            if s == 0:
                assert local == fixed.setdefault((v, first), local)
            if s == 4:
                # The third branch lands last. At M the earlier two signs agree.
                assert local[:3] == fixed.setdefault((v, first, s), local[:3])
            value = observe(local[:4])
            readings.append(value)
            splits = Q["rotate"](v) if flip else v
            assert value == (-1) ** (first.bit_count() + (splits & s).bit_count())
        products[v, first, flip] = tuple(readings)
    assert used == set(parent) - {root}
    timing(lab)
    return products


def check():
    raw = decompress((HERE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    labs = json.loads(raw)
    assert [(x["mount"], x["root"]) for x in labs] == [
        ([4, 1], 1028),
        ([5, 1], 32674306),
        ([6, -1], 32674306),
    ]
    a, b, c = map(audit, labs)
    assert a == b == c and len(a) == 128
    return a


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(len(check()) * 8 * 3, "buyer comparisons verified")
