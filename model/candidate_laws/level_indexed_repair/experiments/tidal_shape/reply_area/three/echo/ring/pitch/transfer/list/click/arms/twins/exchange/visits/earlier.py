"""Compare two releases after a single funding decision at 38 or 3."""

from collections import Counter, defaultdict
from gzip import compress, decompress
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
LAW = next(p for p in HERE.parents if p.name == "level_indexed_repair")
G = run_path(
    str(LAW / "openRSI/switch/transit/intake/dial/radar/inquiry/gateway/visits.py")
)
D = G["G"]["D"]
IDS = run_path(str(HERE / "check.py"))["IDS"]
OUT = HERE / "one.json.gz"
HELD = (60, 72, 84, 96)


def releases():
    a = run_path(str(HERE / "acquire.py"))
    A = a["A"]
    for pr, pair, h, first in a["D"]["singles"]():
        b, idx = A["R"]["SWAP"](A["R"]["A"]["apparatus"](pr), 40, 19)
        for m in HELD:
            for dose in (0, 1):
                args = b, idx, h, pair, first, pair[0], dose, m
                rec = a["run"](*args, False)
                assert rec == a["run"](*args, True)
                yield [pr, pair, h, first, pair[0], dose, m, *rec]


def prefixes(b, paid, relay, i, sponsor, a):
    # Trace local predecessors and matched incoming issues, including both roots.
    end = [0] * len(IDS)
    end[relay], end[sponsor] = i + 1, a + 1
    while True:
        old = sum(end)
        for v, payments in enumerate(paid):
            for r, u, s in payments:
                if r < end[v]:
                    end[u] = max(end[u], s + 1)
        if old == sum(end):
            return tuple(w[:n] for w, n in zip(b, end, strict=True))


def visits(row):
    pr, pair, h, first, src, dose, m, cut, words, _ = row
    b = tuple(map(bytes.fromhex, words))
    paid = D["routes"](pr, b)
    f, v = (7, 4) if pair[0] == 21 else (0, 1)
    u = IDS.index(pair[1])
    assert sum(t >= 3 for t in b[u][:cut]) >= m
    for n, i, a, c, j, gap, stop in G["visits"](b, paid, v):
        if 7 <= n <= 154:
            key = pr, first, tuple(h), v, n, b[v][: i + 1], b[f][: a + 1]
            w = max((s + 1 for r, y, s in paid[v] if y == u and r <= i), default=0)
            yield key, gap, w, b, paid, u, c, j


def original():
    groups = defaultdict(list)
    for row in run_path(str(HERE / "check.py"))["load"]("books"):
        src, dose, cut = row[4], row[5], row[7]
        for key, gap, w, b, paid, u, _, _ in visits(row):
            groups[key].append((gap, w, b, paid, u, src, dose, cut))
    assert len(groups) == 14092
    classes = Counter()
    lengths = Counter()
    for key, cases in groups.items():
        if len({x[0] for x in cases}) < 2:
            continue
        v = key[3]
        f = 7 if v == 4 else 0
        projections = [defaultdict(set) for _ in range(4)]
        for gap, w, b, paid, u, src, dose, cut in cases:
            cone = prefixes(b, paid, v, len(key[-2]) - 1, f, len(key[-1]) - 1)
            assert w and len(cone[u]) == w
            flag = bool(dose and cut < w)
            for d, reading in zip(
                projections, (w, flag, (w, flag), (src, cone)), strict=True
            ):
                d[reading].add(gap)
            lengths[w, flag, gap] += 1
        classes[tuple(any(len(z) > 1 for z in d.values()) for d in projections)] += 1
    assert classes == {(True, False, False, True): 20, (False, True, False, False): 20}
    assert lengths == {
        (94, False, 3): 180,
        (95, False, 3): 180,
        (95, True, 2): 20,
        (106, True, 2): 20,
        (107, True, 3): 20,
    }
    print("Ambiguous prefixes", sum(classes.values()), "visits", sum(lengths.values()))


def follow(rows):
    groups = defaultdict(dict)
    for row in rows:
        pr, pair, h, first, src, dose, m, cut, words, _ = row
        assert src == pair[0] and dose in (0, 1) and m in HELD
        assert cut == 2 * m - 3
        found = 0
        for key, gap, w, b, paid, u, c, j in visits(row):
            if w != 2 * m - 1 or c or j:
                continue
            found += 1
            v = key[3]
            f = 7 if v == 4 else 0
            cone = prefixes(b, paid, v, len(key[-2]) - 1, f, len(key[-1]) - 1)
            assert len(cone[u]) == w
            # Relative to the side payment, compare the second visit.
            mark = next(r for r, y, s in paid[v] if y == u and s == w - 1)
            end = len(key[-2])
            assert b[v][mark:end].count(1) == 2
            assert sum(b[v][z] >= 3 > b[v][z - 1] for z in range(mark + 1, end)) == 2
            assert b[u][cut:w] == bytes([2, 0])
            assert sum(t >= 3 for t in cone[u]) == m
            assert (b[u][w] < 3) == bool(dose)
            # The side's next door-0 issue takes three new receipts or two.
            wait = b[u][w:].index(0)
            assert wait == 5 - dose
            assert [t for t in b[u][w : w + wait] if t < 3] == [1, 2]
            out = next(z for z in range(end, len(b[v])) if b[v][z] < 3)
            assert out - end == 1 + dose and b[v][out] == 2
            arrived = [s for r, y, s in paid[v] if end <= r < out and y == u]
            assert arrived == ([w + wait] if dose else [])
            assert gap == 3 - dose
            group = groups[key, m]
            assert dose not in group
            group[dose] = cone
        assert found == 1
    assert len(groups) == 80
    assert all(group[0] == group[1] for group in groups.values())
    print("Matched earlier payments and predicted gaps", len(groups))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    original()
    if "--fresh" in sys.argv or "--record" in sys.argv:
        data = json.dumps(list(releases()), separators=(",", ":")).encode()
    else:
        data = decompress(OUT.read_bytes())
    assert (
        sha256(data).hexdigest()
        == "3ca0675c9e330f70d6e72447247088206da092379b8585283078a6ed1123def7"
    )
    follow(json.loads(data))
    if "--record" in sys.argv:
        with OUT.open("xb") as f:
            f.write(compress(data, mtime=0))
    assert data == decompress(OUT.read_bytes())
