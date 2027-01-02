"""A reflected-payment test and a lower bound on the spread of receipt intervals."""

from collections import Counter
from fractions import Fraction as F
from gzip import decompress
from hashlib import sha256
from itertools import combinations_with_replacement, pairwise
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parents[1]
BASE = run_path(str(HERE / "two.py"))
X = BASE["X"]
DOORS = X["DOORS"]


def route(z, source, slots):
    # One excess. Every working issue has exactly one following receipt.
    books = {int(a): iter(bytes.fromhex(t)) for a, t in z.items()}
    path = [source]
    while path[-1] != 38:
        v = path[-1]
        x = next(books[v])
        assert 248 <= x <= 250
        u = DOORS[v][x - 248]
        path.append(u)
        if u != 38:
            op = next(books[u])
            assert 251 <= op <= 253 and slots[u][op - 251] == v
    assert all(next(book, None) is None for book in books.values())
    return path


def marks(p, u):
    return [i for i, v in enumerate(p) if v == u and i]


def signs(p):
    def echo(a, b):
        return any(p[i - 1 : i + 2] == [a, b, a] for i in marks(p, b))

    return (
        int(echo(37, 26)),
        int(echo(16, 19)),
        int(min(len(marks(p, v)) for v in (13, 16)) >= 3),
    )


def limit():
    # Witness for an upper approximation. Dates only for the three clocks.
    r = F("2.73205081")
    assert (r - 1) ** 2 > 3 > F("1.73205080") ** 2
    e = F(1, 10**9)
    h = r / 2 - e
    stamp = {
        1: -e - h,
        3: -e,
        4: 0,
        6: e,
        22: e + h,
        24: r - e,
        66: r,
        104: r + 1,
        105: r + 1 + e,
        109: r + 1 + e + h,
        111: 2 * r + 1 - e,
        112: 2 * r + 1,
        114: 2 * r + 1 + e,
    }
    assert sorted(stamp, key=stamp.get) == sorted(stamp)
    return stamp


def check():
    raw = decompress((HERE / "two.json.gz").read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "35e2fb7e0c7be86fed4d5c36f8bb280885b4b5b0d345cee66c6cf11f7a16927e"
    )
    seed, cold, cases, records = json.loads(raw)[1744 - 384]
    assert seed == 1744 and cases == [[34, 37]]
    slots, hand, lane = X["initial"](seed, 0, cold)
    paths = {}
    for prep, prefix, (last,) in records:
        X["trace"](hand, slots, lane, [(v,) for v in prep + [26]], prefix + [last])
        path = route(last, 26, slots)
        paths[tuple(prep)] = path
        if len(prep) <= 1:
            for who, word in zip(prep + [26], prefix + [last], strict=True):
                links = set(pairwise(route(word, who, slots)))
                assert links.isdisjoint({(37, 26), (19, 16)})
    assert all((i,) in paths for i in range(38))
    p = paths[34, 37]
    assert p == paths[37, 34] and signs(p) == (1, 1, 1)
    assert all(
        signs(t) == (0, 0, 0) for k, t in paths.items() if k not in ((34, 37), (37, 34))
    )
    assert paths[()] == paths[37,] == p[:39] + [38]
    assert paths[34,] == p[:66] + [38]
    assert p[65:68] == [37, 26, 37] and p[96:99] == [16, 19, 16]
    assert p[0:5] == [26, 25, 8, 25, 26] and p[104:113] == [
        26,
        25,
        32,
        21,
        32,
        25,
        8,
        25,
        26,
    ]
    stamp = limit()
    for site, indices, previous in (
        (4, [6, 22, 24, 114], 96),
        (25, [1, 3, 105, 109, 111], 77),
        (26, [4, 66, 104, 112], 78),
        (13, [55, 61, 75], 93),
        (16, [88, 96, 98], 93),
        (37, [65, 67], 54),
    ):
        assert sum(op % 8 >= 3 for op in bytes.fromhex(cold[str(site)])) == previous
        assert marks(p, site) == indices
        if site in (4, 25, 26):
            gaps = [stamp[b] - stamp[a] for a, b in pairwise(indices)]
            assert max(gaps) < F("2.732051") * min(gaps)
    counts = Counter()
    for a, b in combinations_with_replacement(range(38), 2):
        _, parts, _ = X["RUN"](DOORS, slots, hand, [a, b, 26])
        candidate = route(parts[-1][1], 26, slots)
        if (a, b) in paths:
            assert candidate == paths[a, b]
        counts[signs(candidate)] += 1
    assert counts == {
        (0, 0, 0): 653,
        (0, 1, 0): 31,
        (0, 0, 1): 16,
        (1, 1, 0): 12,
        (0, 1, 1): 10,
        (1, 0, 0): 10,
        (1, 1, 1): 8,
        (1, 0, 1): 1,
    }
    print("Both echoes require two grants. All 741 two-grant controls", counts)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
