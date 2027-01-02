from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
X = run_path(str(HERE / "read.py"))
SITES = range(38)
AUDIENCE = (13, 16)


def count(z):
    return tuple(
        sum(op >= 251 for op in bytes.fromhex(z.get(str(w), ""))) for w in AUDIENCE
    )


def check():
    raw = decompress((HERE / "two.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "35e2fb7e0c7be86fed4d5c36f8bb280885b4b5b0d345cee66c6cf11f7a16927e"
    )
    assert set(X["DOORS"][13]).isdisjoint(X["DOORS"][16])
    tally = Counter()
    examples = []
    for seed, (key, books, cases, records) in zip(
        range(384, 2432), json.loads(raw), strict=True
    ):
        assert key == seed
        slots, hand, lane = X["initial"](seed, 0, books)
        doors = X["DOORS"]
        ready = [
            v
            for v in SITES
            if doors[v][hand[v]] == 38
            and set([v, *doors[v]]).isdisjoint((12, 13, 16, 17))
        ]
        assert cases == [
            [a, b]
            for a, b in combinations(ready, 2)
            if a // 2 != b // 2
            and b not in doors[a]
            and set(doors[a]) & set(doors[b]) == {38}
        ]
        tally["openings"] += bool(cases)
        tally["pairs"] += len(cases)
        if not cases:
            assert not records
            continue
        data = {}
        during = {}
        earlier = {}
        for p, prefix, (z,) in records:
            pair = tuple(p)
            assert pair not in data
            X["trace"](hand, slots, lane, [(v,) for v in p + [26]], prefix + [z])
            if len(p) == 1 and any(p[0] in c for c in cases):
                assert prefix == [{str(p[0]): bytes([248 + hand[p[0]]]).hex()}]
            data[pair] = z
            during[pair] = count(z)
            earlier[pair] = tuple(sum(count(q)[i] for q in prefix) for i in range(2))
        peak = tuple(
            max(during[v,][i] + earlier[v,][i] for v in SITES) for i in range(2)
        )
        for a, b in cases:
            assert data[a, b] == data[b, a] and earlier[a, b] == earlier[b, a] == (0, 0)
            blank, A, B, AB, AA, BB = row = tuple(
                during[t] for t in ((), (a,), (b,), (a, b), (a, a), (b, b))
            )
            if min(AB) >= 3:
                tally["one duplicate"] += any(min(t) < 3 <= max(t) for t in (AA, BB))
                tally["both duplicate"] += any(min(t) >= 3 for t in (AA, BB))
            if (
                min(AB) >= 3
                and min(blank) < 3
                and not any(min(during[v,]) >= 3 for v in SITES)
            ):
                tally["joint one duplicate"] += any(
                    min(t) < 3 <= max(t) for t in (AA, BB)
                )
                tally["joint both duplicate"] += any(min(t) >= 3 for t in (AA, BB))
            if seed == 1744 and (a, b) == (34, 37):
                for j, expected in zip(
                    AUDIENCE, ([2, 22, 14], [27, 5, 19]), strict=True
                ):
                    assert sum(op % 8 >= 3 for op in bytes.fromhex(books[str(j)])) == 93
                    assert [
                        slots[j][op - 251]
                        for op in bytes.fromhex(data[a, b][str(j)])
                        if op >= 251
                    ] == expected
                assert sum(len(page) // 2 for page in data[a, b].values()) == 239
            if min(AB) < 3:
                status = "short"
            elif min(blank) >= 3:
                status = "blank"
            elif any(min(during[v,]) >= 3 for v in SITES):
                status = "cheaper"
            else:
                tally["joint"] += 1
                if any(max(c) >= 3 for c in (blank, A, B)):
                    status = "one already"
                elif min(AA) >= 3 or min(BB) >= 3:
                    status = "duplicate"
                elif max(peak) >= 3:
                    status = "timing"
                else:
                    status = "strong"
                    examples.append((seed, a, b, row, peak))
                    tally["fooled"] += max(AA + BB) >= 3
            tally[status] += 1
    assert tally == {
        "pairs": 114,
        "openings": 96,
        "short": 94,
        "joint": 15,
        "one already": 10,
        "one duplicate": 7,
        "joint one duplicate": 6,
        "cheaper": 4,
        "timing": 4,
        "both duplicate": 3,
        "joint both duplicate": 2,
        "blank": 1,
        "strong": 1,
        "fooled": 0,
    }
    assert examples == [
        (1744, 34, 37, ((0, 0), (2, 0), (0, 0), (3, 3), (2, 0), (0, 0)), (2, 1))
    ]
    print(tally, examples)
    return examples


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
