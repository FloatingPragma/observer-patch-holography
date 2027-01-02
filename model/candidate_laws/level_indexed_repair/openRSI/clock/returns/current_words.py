"""Read both sponsor counts on the cuts defining the current at 23."""

from collections import Counter, defaultdict
from bisect import bisect_right
from runpy import run_path
from pathlib import Path
from hashlib import sha256
from itertools import combinations
from gzip import decompress
import json

HERE = Path(__file__).resolve().parent
PACKET = run_path(str(HERE / "packets.py"))
books = PACKET["books"]


def panels():
    extras = {
        HERE
        / "relay_square.jsonl.gz": "318713f886841a73c09488c2c5c048d859d2771c4870b9702eaf1f38fece20c3",
        HERE.parents[2]
        / "experiments/tidal_shape/registration/sky/grant.jsonl.gz": "9fb022b29a26493a7ba9f61d7b4c07fc611c19ad215c216729fcf2a4c41f6188",
    }
    for path, digest in extras.items():
        data = decompress(path.read_bytes())
        assert sha256(data).hexdigest() == digest
        yield [json.loads(line) for line in data.splitlines()]
    for name, digest in PACKET["ARCHIVES"].items():
        data = decompress((PACKET["EX"] / (name + ".json.gz")).read_bytes())
        assert sha256(data).hexdigest() == digest
        yield json.loads(data)


def contacts(words):
    pos = defaultdict(list)
    for u, book in words.items():
        for i, v in enumerate(book):
            pos[u, v].append(i)
    return pos


def latest(pos, path, cut):
    # Last issue in the causal past, traversing the path backwards.
    for a, b in zip(path, path[1:]):
        i = bisect_right(pos[a, b], cut)
        if not i:
            return -1
        cut = pos[b, -a][i - 1]
    return cut


def measure(row):
    w = books(row)
    pos = contacts(w)
    ring = (23, 10, 3, 8, 21, 38)

    def cut(k):
        j = pos[23, 40][k - 1]
        while w[23][j + 1] > 0:
            j += 1
        ends = {23: j}
        for path in (ring, ring[:1] + ring[:0:-1]):
            for m, v in enumerate(path[1:], 1):
                ends[v] = max(ends.get(v, -1), latest(pos, path[: m + 1], j))
        return ends

    a, b = cut(77 + 4 * row[1]), cut(78 + 4 * row[1])
    out = [0] * 4
    for i, u in enumerate(ring):
        for v in w[u][a[u] + 1 : b[u] + 1]:
            z = int(-v == ring[(i + 1) % 6]) - int(-v == ring[i - 1])
            side = int(38 not in (u, -v))
            out[side] += z
            out[side + 2] += abs(z)
    return (
        tuple(out),
        tuple(w[u][a[u] + 1 : b[u] + 1] for u in ring),
        tuple((a[u], b[u]) for u in ring),
    )


def predict(words, earlier):
    a, b = words[0], words[3]
    if not b:
        raw = 37 if 10 in a else 39
    elif 3 not in b or b[: b.index(3)].count(-19) < 2:
        raw = 38
    else:
        raw = 39
    excess = (
        raw == 37
        or sorted(a) == [-40, 10, 38, 40]
        or (len(b) == 9 and sorted(a) == [-40, 38, 40] and earlier % 2 == 1)
    )
    return raw, int(excess)


def check():
    data = []
    for group in panels():
        for row in group:
            record, words, loc = measure(row)
            prior = loc[2][0] + 1
            s = row[1]
            reports = row[9][0][40 + 2 * s] - 2 * s, row[8][0][41 + 2 * s] - 40 - 2 * s
            assert predict(words, prior) == reports, (row[:6], words, prior, reports)
            data.append((words, prior, reports, record))
        print("Joint counts correct on", len(group), "rows", flush=True)
    assert len(data) == 1516
    square = data[:512]

    def conflicts(sites, answer):
        classes = defaultdict(set)
        for w, _, z, _ in square:
            classes[tuple(w[i] for i in sites)].add(answer(z))
        return len(classes), sum(len(v) > 1 for v in classes.values())

    def count(z):
        return z[0]

    assert conflicts(range(6), count) == (73, 0)
    assert conflicts(range(6), lambda z: z[1]) == (73, 2)
    assert conflicts((3,), lambda z: z[0] == 38) == (21, 0)
    assert all(conflicts((i,), count)[1] > 0 for i in range(6))
    assert [
        pair for pair in combinations(range(6), 2) if conflicts(pair, count)[1] == 0
    ] == [(0, 3), (1, 3)]
    for j in (167, 423):
        w, p, z, _ = square[j]
        v, q, t, _ = square[j + 64]
        assert w == v and (p, q) == (114, 115) and (z, t) == ((38, 0), (38, 1))
    table = Counter((rec[:2], ans) for w, p, ans, rec in square)
    for k, z, n in (((1, 2), (38, 0), 16), ((0, 0), (39, 0), 48)):
        assert table[k, z] == n and sum(table[u, v] for u, v in table if u == k) == n
    assert [square[i][3] for i in (376, 383)] == [(1, 2, 3, 6), (0, 0, 0, 0)]
    print("73 six-relay records, two Z ambiguities. Raw pairs (8,23) and (8,10).")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
