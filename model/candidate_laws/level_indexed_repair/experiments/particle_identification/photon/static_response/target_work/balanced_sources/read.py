"""Reconstruct a receiver's balanced-source readings and test the boundary forecast."""

from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path
import gzip
import json

HERE = Path(__file__).resolve().parent
PARENT = run_path(str(HERE.parent / "read.py"))
PAIRS = (
    (1, 3, 3, 3, 3),
    (2,) * 5,
    (5, 3, 3, 3, 3),
    (4,) * 5,
    (0, 2, 2, 2, 2),
    (1, 1, 1, 1, 3),
)


def predict(g, forward, pattern):
    # One third of each exterior-door issue at a promoted site comes back.
    source = [sum(row[i] for i in pattern) for row in g]
    if not forward:
        return source
    matrix = [[3 * int(i == j) - g[i][j] for j in forward] for i in forward]
    returns = PARENT["solve"](matrix, [source[i] for i in forward])
    return [
        amount + sum(g[i][j] * x for j, x in zip(forward, returns, strict=True))
        for i, amount in enumerate(source)
    ]


def counts(d, key, reverse):
    sites = d["sites"]
    forward, dose = d["settings"][key]
    enabled = {*sites[:6], *(sites[6 + j] for j in forward), *d.get("children", [])}
    books = d["campaigns"][f"{key}/{int(reverse)}"]
    order = list(range(6))
    if reverse:
        order.reverse()
    assert [p for p, _ in books] == order
    hand = dict.fromkeys(sites, 0)
    hand.update(zip(sites[: len(d["initial"])], d["initial"], strict=True))
    stock = Counter({u: 1 for u in sites})
    clock = Counter()
    rows = {}
    for label, page in books:
        raw = {int(u): bytes.fromhex(s) for u, s in page.items()}
        assert set(raw) <= set(sites)
        credit0 = clock[sites[0]]
        for i in PAIRS[label]:
            stock[sites[i]] += dose
        sent, received = Counter(), Counter()
        for u, journal in raw.items():
            near, payers = d["chart"][str(u)]
            for word in journal:
                if word < 3:
                    assert u in enabled and stock[u] > 1 and word == hand[u]
                    hand[u] = (word + 1) % 3
                    stock[u] -= 1
                    sent[u, near[word]] += 1
                else:
                    assert word < 6
                    stock[u] += 1
                    clock[u] += 1
                    received[payers[word - 3], u] += 1
        assert sent == received
        assert all(stock[u] == 1 for u in enabled)
        for u in enabled:
            assert len({sent[u, v] for v in d["chart"][str(u)][0]}) == 1
        # Observer 0 counts only its own issues through its calibrated exterior door.
        out = sent[sites[0], sites[6]]
        assert 3 * out == clock[sites[0]] - credit0 + dose * PAIRS[label].count(0)
        edges = list(zip(sites[:6], sites[6:12], strict=True))
        rows[label] = (
            out,
            [sent[u, v] for u, v in edges],
            [sent[v, u] for u, v in edges],
        )
    assert sum(stock.values()) - len(sites) == 30 * dose
    return [rows[i] for i in range(6)]


def distance_control(matrices):
    fits = {}
    for key in ("near", "far", "one"):
        g = matrices[key]
        # Point inversion about one of four positions reduces Ptolemy to a
        # triangle inequality. Unknown per-site gains cancel in the three products.
        ratios = []
        for a, b, c, d in combinations(range(6), 4):
            small, middle, large = sorted(
                1 / (g[i][j] * g[k][l])
                for i, j, k, l in ((a, b, c, d), (a, c, b, d), (a, d, b, c))
            )
            ratios.append(large / (small + middle))
        assert len(ratios) == 15 and min(ratios) > 1
        if key == "one":
            continue
        a, b, c = g[0][1:4]
        assert a > b > c > 0

        def embedding_equation(zero):
            return ((zero + c) / (zero + a)) ** 2 + ((zero + c) / (zero + b)) ** 2 - 1

        lo, hi = F(0), F(1)
        assert embedding_equation(lo) < 0 < embedding_equation(hi)
        for _ in range(45):
            mid = (lo + hi) / 2
            if embedding_equation(mid) > 0:
                hi = mid
            else:
                lo = mid
        assert ((lo + a) / (lo + b)) ** 2 < 3
        fits[key] = (lo, hi)
    assert fits["far"][1] < fits["near"][0]
    return fits


def audit():
    data = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert data["programs"] == list(map(list, PAIRS))
    assert set(data["settings"]) == {"near", "far", "1+5", *map(str, range(6))}
    matrices = PARENT["STATIC"]["read_archive"]("books.json.gz")[1]
    g = matrices["near"]
    assert g[0] == [F(k, 40) for k in (18, 7, 3, 2, 3, 7)]
    results = {}
    for key, (promoted, dose) in data["settings"].items():
        sites = (
            list(range(6))
            if key == "far"
            else ([] if key == "near" else list(map(int, key.split("+"))))
        )
        assert promoted == sites
        expected = [[dose * x for x in predict(g, sites, p)] for p in PAIRS]
        rows = counts(data, key, False)
        assert counts(data, key, True) == rows
        assert expected == [row[1] for row in rows]
        readings = [row[0] for row in rows]
        results[key] = [
            a - b for a, b in zip(readings[::2], readings[1::2], strict=True)
        ]
    assert results["near"] == results["0"] == [0, 0, 0]
    assert results["far"] == [-9, -9, -33] and results["1+5"] == [0, 0, -49]
    # The templates below use only the near reference. Any positive return gain
    # and the unknown positive detector gain multiply both components together.
    for k in range(1, 6):
        shape = [
            sum(g[k][j] for j in a) - sum(g[k][j] for j in b)
            for a, b in zip(PAIRS[:4:2], PAIRS[1:4:2], strict=True)
        ]
        assert any(shape)
        matches = []
        for j in range(1, 6):
            u, v = results[str(j)][:2]
            if shape[0] * v == shape[1] * u and shape[0] * u + shape[1] * v > 0:
                matches.append(j)
        assert matches == [k]
    fits = distance_control(matrices)
    return results, fits


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    results, fits = audit()
    for name, contrasts in results.items():
        print(name, contrasts)
    for name, (lo, hi) in fits.items():
        print(
            name,
            "one compatible inverse-distance reference correction",
            float((lo + hi) / 2),
        )
