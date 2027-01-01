"""How long can the paid detectors look fresh under all public settings?"""

from collections import Counter, defaultdict
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import product
import json
from pathlib import Path
from runpy import run_path

W = run_path(str(Path(__file__).with_name("window.py")))
N, C, READER, SOURCE = (W[s] for s in ("N", "C", "READER", "SOURCE"))
ALL = tuple(product(range(3), repeat=4))


def decode(b):
    return (
        ((b >> 9) & 7)
        | ((((b >> 6) ^ (b >> 4)) & 1) << 3)
        | (((b >> 15) & 1) << 4)
        | ((b & 7) << 5)
        | ((((b >> 8) ^ (b >> 13)) & 1) << 8)
    )


def sign(reply, question):
    return (-1) ** sum((reply[k] >> i) & 1 for i, k in enumerate(question) if k < 3)


def products_and_d(tables):
    for table in tables.values():
        assert table[:256] == table[256:]
        for setting in ALL:
            by_six = {}
            for w, reply in enumerate(table[:256]):
                key = w & 231  # bits r,p,q and ticket
                pair = sign(reply, setting), reply[setting[3]] >> 3
                assert by_six.setdefault(key, pair) == pair
            if setting.count(1) % 2 == setting.count(2) % 2 == 0:
                assert all(v[0] == by_six[k & 224][0] for k, v in by_six.items())


def subtract(target, source, factor):
    for k, n in source.items():
        target[k] = target.get(k, F()) - factor * n
        if not target[k]:
            del target[k]


def eliminate(rows, goal):
    """Express one eight-entry ticket function in the span of sign products."""
    basis = {}
    for key, row in rows:
        vec = {j: F(x) for j, x in enumerate(row) if x}
        weights = {key: F(1)}
        while vec:
            j = min(vec)
            if j not in basis:
                basis[j] = vec, weights
                break
            a, b = basis[j]
            factor = vec[j] / a[j]
            subtract(vec, a, factor)
            subtract(weights, b, factor)
    vec = {j: F(x) for j, x in enumerate(goal) if x}
    weights = {}
    while vec:
        j = min(vec)
        a, b = basis[j]
        factor = vec[j] / a[j]
        subtract(vec, a, factor)
        subtract(weights, b, -factor)
    return weights


def certificate(tables, axes, questions, low, tickets):
    # Separate the five low-bit characters. Check every final coefficient
    # identity directly on the original responses, independent of this split.
    groups = defaultdict(list)
    data = {}
    for axis, question in product(axes, questions):
        key = axis, question
        row = [sign(reply, question) for reply in tables[axis, 0][:256]]
        data[key] = row
        mask = sum(1 << j for j in range(5) if row[1 << j] != row[0])
        groups[mask].append((key, row[::32]))
    weights = {}
    for m in range(32):
        if not m & ~low:
            part = eliminate(groups[m], tickets)
            subtract(weights, part, -F(1, 1 << low.bit_count()))
    target = [tickets[w >> 5] if not w & low else 0 for w in range(256)]
    assert [
        sum(c * data[key][w] for key, c in weights.items()) for w in range(256)
    ] == target
    return weights, target


def ceilings(tables):
    whole, f = certificate(
        tables, (0, 7), product(range(4), repeat=4), 31, (1, 0, 1, 0, 0, -1, 0, 0)
    )
    pooled, g = certificate(tables, (1,), ALL, 6, (0, 1, 0, 0, 0, 0, 0, 0))
    assert sum(f) == 1 and sum(g) == 8
    assert N * F(sum(f), 256) ** 3 == F(1, 32)
    assert N * F(sum(g), 256) ** 4 == F(1, 2)
    print("Exact identities on 256 words. Terms", len(whole), len(pooled))
    return f, g


def replay(row, blocks, table, f, g):
    step = 3 * pow(READER["H"][0], -1, N) % N
    actual = [blocks[(p * step) % N] for p in READER["marks"](row, extra=6)]
    assert len(actual) == N + 6 and len(set(actual[:N])) == N
    assert all(a >> 3 == b & 65535 for a, b in zip(actual, actual[1:]))
    words = [decode(b) for b in actual]
    pairs = Counter(zip(words[:N], words[1:]))
    assert len(pairs) == 512**2 and set(pairs.values()) == {2}
    del pairs
    odd = [sign(r, (1, 0, 0, 0)) for r in table]
    z = [sign(r, (0, 0, 0, 0)) for r in table]
    assert sum(odd[a] == z[b] == 1 for a, b in zip(words[:N], words[1:])) == 65536
    # Direct controls. These use only public signs at the chosen settings.
    same = [((u >> 3) ^ u) & 1 == 0 for u, _, _ in table]
    assert sum(same[a] and z[b] == 1 for a, b in zip(words[:N], words[1:])) == 65536
    assert not any(
        same[a] and z[b] == z[c] == 1
        for a, b, c in zip(words[:N], words[1:], words[2:])
    )
    assert not any(odd[a] == -1 and z[b] == 1 for a, b in zip(words[:N], words[3:]))
    m = [sign(r, (0, 0, 1, 1)) for r in table]
    good = bytes(int(m[w] == 1) for w in words)
    assert W["hits"](good, 6) == 31250
    seventh = W["hits"](good, 7)
    assert seventh != N * F(5, 8) ** 7
    one = bytes(g[w & 255] for w in words)
    assert W["hits"](one, 3) == 16
    fourth = W["hits"](one, 4)
    signed = [f[w & 255] for w in words]
    assert sum(a * b for a, b in zip(signed[:N], signed[1:])) == 8
    third = sum(a * b * c for a, b, c in zip(signed[:N], signed[1:], signed[2:]))
    print(
        "VUUU+ then Z+ 65536. Triple score, fourth count and seventh M",
        third,
        fourth,
        seventh,
    )
    return third, fourth, seventh


def main():
    native, _ = run_path(str(SOURCE.parent / "read.py"))["archive"]()
    tables = {(a, n): C["table"](native, a, n) for a, n in product(C["AXES"], (0, 1))}
    products_and_d(tables)
    f, g = ceilings(tables)
    blocks = W["windows"]()
    raw = decompress((SOURCE / "books.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == READER["DIGEST"]
    rows = json.loads(raw)
    assert len(rows) == 4
    a, *rest = [replay(row, blocks, tables[1, 0], f, g) for row in rows]
    assert all(v == a for v in rest)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    main()
