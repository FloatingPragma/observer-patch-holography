"""Check the native receipts and two nonconstant conserved meters on the same chart."""

from collections import Counter
from fractions import Fraction as Q
import gzip
import json
from pathlib import Path
from runpy import run_path
import struct

HERE = Path(__file__).resolve().parent
ZERO = Q(0)
CALIBRATED = {3225, 3048, 3046, 2875, 2388, 3227, 2877}
SIX = (639, 720, 807, 718, 637, 560)
TARGET = 6259


def witnesses(rows, exits):
    leaves = {
        -1: (6251, 6255, 6259, 6263, 6269, 6271, 6275, 6281, 6283, 6287, 6293, 6295, 6299),
        +1: (6253, 6257, 6261, 6265, 6267, 6273, 6277, 6279, 6285, 6289, 6291, 6297, 6347),
    }
    stock = {}
    for sign, group in leaves.items():
        for u in group:
            v, = (v for v in rows[u] if v in rows)
            assert u not in stock and v not in stock
            stock[u], stock[v] = Q(sign, 2), Q(sign, 6)
    outlet = {}
    for u, k in exits:
        total = 3 * stock.get(u, ZERO) - sum(stock.get(v, ZERO) for v in rows[u])
        value = total / sum(v not in rows for v in rows[u])
        if value:
            outlet[u, k] = value
    assert len(stock) == 52 and len(outlet) == 54
    assert (min(outlet.values()), max(outlet.values())) == (Q(-2, 3), Q(2, 3))
    raw = json.loads((HERE / "terminal_comparison.json").read_text())
    stocks2 = {int(u): Q(v) for u, v in raw["stock"].items()}
    outlets2 = {tuple(map(int, edge.split("/"))): Q(v) for edge, v in raw["outlet"].items()}
    assert len(stocks2) == 72 and len(outlets2) == 65
    return (stock, outlet), (stocks2, outlets2)


def verify_meter(rows, exits, stocks, outlets):
    assert set(stocks) <= set(rows) and set(outlets) <= set(exits)
    assert all(1 + v > 0 for v in (*stocks.values(), *outlets.values()))
    hands = {}
    for u, doors in rows.items():
        h = 1 + stocks.get(u, ZERO)
        charges = [1 + (stocks.get(v, ZERO) if v in rows else outlets.get((u, k), ZERO))
                   for k, v in enumerate(doors)]
        hands[u] = (ZERO, h - charges[0], 2 * h - charges[0] - charges[1])
        for k, value in enumerate(charges):
            increment = hands[u][(k + 1) % 3] - hands[u][k]
            assert value - h + increment == 0
    for u in CALIBRATED | set(SIX) | {5929, 1582, 3432}:
        assert u not in stocks and all(v in rows and v not in stocks for v in rows[u])
        assert hands[u] == (0, 0, 0)
    return hands


def archival_tests(sites, exits, meters):
    index = {u: i for i, u in enumerate(sites)}
    for file, expected in (("books", 36), ("biased", 16), ("after_collection/books", 20)):
        data = json.loads(gzip.decompress((HERE.parent / (file + ".json.gz")).read_bytes()))
        if "gates" in data:
            assert data["sites"] == sites
            records = [arm for gate in data["gates"].values() for arm in gate["panel"].values()]
        else:
            records = [arm for stages in data.values() for arm in stages]
        assert len(records) == expected
        half = []
        for record in records:
            raw = bytes.fromhex(record["paid"])
            assert len(raw) == 12 * len(sites)
            counts = {(u, k): struct.unpack_from("<I", raw, 12 * index[u] + 4 * k)[0]
                      for u, k in exits}
            first, second = [sum(counts[edge] * v for edge, v in coeff.items())
                             for _, coeff in meters]
            half.append(first)
            assert second == 0
        observed = (half.count(0), min(half), max(half))
        assert observed == {"books": (2, Q(-7, 3), Q(5, 3)),
                            "biased": (0, -2, Q(1, 3)),
                            "after_collection/books": (3, Q(-19, 6), Q(17, 6))}[file]


def read_capture(rows):
    book = json.loads((HERE / "books.json").read_text())
    assert (book["level"], book["seed"]) == (202, 1480)
    assert book["incoming"] == [[5769, 6010, 248, 252, 345, 255],
                                [6010, 6259, 249, 251, 258, 86],
                                [6259, 6452, 248, None, 89, None]]
    for u, v, out, inc, _, _ in book["incoming"]:
        assert rows[u][out % 8] == v
        if v in rows:
            assert sorted(w for w in rows[v] if w in rows)[inc % 8 - 3] == u
    assert rows[TARGET] == [6452, 6010, 6452]
    for keep in (0, 1):
        arm = book["arms"][str(keep)]
        assert arm["catch"] == (book["incoming"][1] if keep else None)
        assert set(arm["tests"]) == {str(n) for n in range(5)}
        for n in range(5):
            payments = arm["tests"][str(n)]
            assert [p[1] for p in payments] == [6452, 6010][:max(0, n + keep - 1)]
            for j, (u, v, out, inc, debit, credit) in enumerate(payments):
                assert u == TARGET and out % 8 == j and rows[u][j] == v and debit == 89 + j
                if v == 6010:
                    assert sorted(w for w in rows[v] if w in rows)[inc % 8 - 3] == u
                    assert credit == 256
                else:
                    assert inc is None and credit is None


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    sites, rows, exits = run_path(str(HERE.parents[4] / "outlet_fraction/read.py"))["graph"]()
    meters = witnesses(rows, exits)
    for stock, outlet in meters:
        verify_meter(rows, exits, stock, outlet)
    assert [1 + stock[TARGET] for stock, outlet in meters] == [Q(1, 2), Q(3, 4)]
    read_capture(rows)
    archival_tests(sites, exits, meters)
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "calibrated-circuit-caught-unit" and deck["rows"] == ["OW-01"]
    assert [[v["value"] for v in frame["values"]] for frame in deck["frames"]] == [
        ["258 / 86", "90 / 256"], ["2 / 3", "1"], ["1 / 1/2", "1 / 3/4", "72 / 72"],
        ["0.52683", "25 / 34"]]
    print("Two conserved, strictly positive stock/collector calibrations pass all three doors.")
    print("A caught unit saves one grant. Its inferred coefficients are 1, 1/2 and 3/4.")
    print("The 3/4 meter also matches all 72 aggregate outlet readings exactly.")
