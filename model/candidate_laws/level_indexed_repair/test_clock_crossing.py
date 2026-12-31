"""Clock comparisons on v0.1. No service timestamps or monitor input to the ticket reader."""

from fractions import Fraction as Q
import gzip
from hashlib import sha256
from itertools import product
from pathlib import Path
from runpy import run_path

import pytest

from .experiments.paired_ticks import bounds


HERE = Path(__file__).resolve().parent / "experiments" / "clock_crossing"
read = run_path(str(HERE / "read.py"))


@pytest.fixture(scope="module")
def bank():
    raw = gzip.decompress((HERE / "records.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == (
        "7528336e190331a95ca0bf4be85756c6457d2684d66abfa0ab468f0f6742a17a"
    )
    return read["load"]()


def test_single_chain_and_independent_priority_control(bank):
    rows = bank["main"]
    assert [r["case"] for r in rows] == [
        ["seed", 942], ["seed", 3508], ["muted", 0, 0],
        ["muted", 2, 2], ["live", 0, 0], ["live", 2, 2],
    ]
    for row, control, expected in zip(
        rows, bank["control"], ("ABBAAB", "BAABBA", "BAABBA", "ABBAAB", "BAABBA", "ABBAAB"),
        strict=True,
    ):
        assert all(control[k] == row[k] for k in ("case", "first", "marks"))
        assert len(row["books"]) == 158
        assert read["first"](row["books"]["13"]) == row["first"]
        marks = read["order"](row["books"])
        assert marks == row["marks"]
        assert read["comparison"](marks) == (expected, 0)
        visits = read["route"](row["books"])
        assert "".join({13: "A", 50: "B"}.get(u, "") for u in visits) == expected
    for u in ("13", "50"):
        assert rows[0]["books"][u] == rows[1]["books"][u]
        assert rows[2]["books"][u] == rows[3]["books"][u]
        assert len(rows[0]["books"][u]) == 7
        assert all("latestForeignCredit" not in entry for entry in rows[0]["books"][u])
    assert rows[4]["books"]["50"] == rows[5]["books"]["50"]
    assert [s["first"] for s in rows[2:]] == [[2, 2], [2, 2], [2, 18], [2, 2]]
    visits = read["route"](rows[2]["books"])
    assert [h for h in visits if h in (13, 50, 11)] == [50, 13, 13, 11, 11, 50, 50, 11, 13]


def test_two_books_do_not_fix_the_second_crossing(bank):
    held = bank["changes"]
    sites = sorted(set(map(int, bank["main"][4]["books"])) - {1, 2, 13, 33, 50})
    assert len(sites) == 153
    assert [tuple(s["case"]) for s in held] == list(product(range(3), range(3), sites, (1, 2)))
    assert read["score"](bank["grid"]) == {"hit": 9}
    assert read["score"](held) == {"hit": 2498, "miss": 189, "refused": 31, "missing": 36}
    assert sum(sum(map(len, r["marks"])) for r in held) == 16552
    for row in held:
        marks = row["marks"]
        assert read["comparison"](marks) == (read["merge"](read["flags"](marks)), 0)
    a, b = [s for s in held if "books" in s]
    assert (a["case"], b["case"]) == ([0, 0, 0, 1], [0, 0, 40, 2])
    for u in ("13", "50"):
        assert a["books"][u] == b["books"][u]
    for s, expected in ((a, "BAABBA"), (b, "BABAAB")):
        assert read["first"](s["books"]["13"]) == s["first"] == [2, 18]
        assert read["order"](s["books"]) == s["marks"]
        assert read["comparison"](s["marks"]) == (expected, 0)
        visits = read["route"](s["books"])
        assert "".join({13: "A", 50: "B"}.get(u, "") for u in visits) == expected


def test_unordered_receipts_and_compression_failure(bank):
    rows = bank["extra"]
    sites = sorted(set(map(int, bank["main"][4]["books"])) - {1, 2, 13, 33, 50})
    assert [r["case"] for r in rows] == [[i, i, h] for i, h in product((0, 2), sites)]
    ambiguities = [read["comparison"](r["marks"])[1] for r in rows]
    assert sum(bool(n) for n in ambiguities) == 25
    assert sum(ambiguities) == 67
    assert sum(len(a)*len(b) for a, b in (s["marks"] for s in rows)) == 2976
    assert sum(sum(map(len, r["marks"])) for r in rows) == 1910
    assert sum(a[0] == b[0] == 0 for a, b in (s["marks"] for s in rows)) == 10
    for s in rows:
        assert bool(s["first"][1] & 16) == (s["marks"][0][0] > 0)
    p, q = (next(s for s in rows if s["case"] == [2, 2, h]) for h in (12, 46))
    assert p["first"] == q["first"]
    assert read["flags"](p["marks"]) == read["flags"](q["marks"])
    assert p["marks"][1] == [1, 1, 4] and q["marks"][1] == [2, 2, 3]


def test_rank_limits_and_coding_over_all_short_interleavings(bank):
    # Independently enumerate feasible ranks under each set of known comparisons.
    for n in range(9):
        for order in product("AB", repeat=n):
            m = [[order[:i].count(peer) for i, t in enumerate(order) if t == home]
                 for home, peer in ("AB", "BA")]
            assert read["merge"](read["flags"](m)) == "".join(order)
    for row in bank["extra"]:
        a, b = row["marks"]
        possible = [set() for _ in a]

        def extend(i, j, prefix):
            if i == len(a) and j == len(b):
                for seen, rank in zip(possible, prefix, strict=True):
                    seen.add(rank)
            if i < len(a) and a[i] <= j:
                extend(i+1, j, prefix+[i+j+1])
            if j < len(b) and b[j] <= i:
                extend(i, j+1, prefix)

        extend(0, 0, [])
        assert [set(range(lo, hi+1)) for lo, hi in read["ranks"](a, b)] == possible


def chord_limits(peak, turn):
    # Positive power series at k/2. Bound the omitted tail by a geometric sum.
    k = min(peak, Q(turn))
    z = (k/2)**2
    assert 0 < k <= 14
    term = Q(1)
    lo = Q(0)
    for i in range(32):
        lo += term * (1 - k/peak + k/peak/(2*i+1))
        term *= z / ((2*i+1)*(2*i+2))
    assert z / (65*66) < Q(1, 2)
    return lo, lo + 2*term


def test_peak_acceleration_needed_in_flat_chart():
    # The independent paired-tick tests rederive these input bounds from contacts.
    for menu, floor, turn in (
        ("twelve", "7.5252", 20), ("prefix", "9.6260", 20),
        ("grant14", "13.3863", 20), ("grant14", "42.6049", 10),
    ):
        target = Q(bounds.LIMITS[menu], bounds.SCALE)
        peak = Q(floor)
        assert chord_limits(peak, turn)[1] < target
        assert chord_limits(peak+Q(1, 10000), turn)[0] > target
    lo, hi = chord_limits(Q("3.5592"), 4)
    assert 1 < lo and hi*hi < hi+1
    lo, _ = chord_limits(Q("3.5593"), 4)
    assert lo*lo > lo+1
