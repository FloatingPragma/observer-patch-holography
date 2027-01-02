"""Displaced groups in the 1510--1525 archive. All clocks count actual receipts."""

from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
from runpy import run_path

CUT = Path(__file__).resolve().parents[1] / "cut_variance"
FRESH = CUT / "nested_sources/annular_balance/regional_algebra/stock/parity/fresh"


def collect():
    reader = run_path(str(FRESH / "read.py"))
    geometry = reader["load"](CUT / "books-202-1500.json.gz")
    sites = {int(k): v for k, v in geometry["sites"].items()}
    sink = geometry["sink"]

    def ball(c):
        g = {c}
        for _ in range(6):
            g.update({x for v in g if v != sink for x in sites[v]["near"]})
        return g

    # Any qualifying centre reaches 0 within six reciprocal contacts.
    for h, row in sites.items():
        assert all(x == sink or h in sites[x]["near"] for x in row["near"])
    groups = {}
    for c in sorted(ball(0)):
        g = ball(c)
        if (
            len(g) == 80
            and {0, 3, 4, 6, 9} <= g
            and sink not in g
            and all(sink not in sites[v]["near"] for v in g)
        ):
            groups[c] = sorted(g)
    assert list(groups) == [0, 1, 2, 3, 6, 7, 8, 9, 18, 19]
    books = reader["load"](FRESH / "books.json.gz")
    full = []
    for seed in map(str, range(1510, 1526)):
        assert set(books[seed]["arms"]) == set(reader["KEYS"])
        for key in reader["KEYS"]:
            raw = books[seed]["arms"][key]["source"]
            reader["audit_source"](key, raw, sites, sink)
            full.append(
                {
                    int(k): bytes(x % 8 - 3 for x in bytes.fromhex(w) if (x % 8) >= 3)
                    for k, w in raw.items()
                }
            )
    assert len(full) == 256
    return groups, full


def check():
    groups, full = collect()
    shared = sorted(set.intersection(*(set(g) for g in groups.values())))
    assert shared == [
        0,
        1,
        2,
        3,
        4,
        5,
        6,
        7,
        8,
        9,
        10,
        11,
        16,
        17,
        18,
        19,
        20,
        21,
        34,
        35,
    ]

    def difference(a, b):
        return {u for u in shared if full[a].get(u, b"") != full[b].get(u, b"")}

    # Six mandatory witnesses and two disjoint binary choices.
    forced = {
        (64, 65): 0,
        (80, 84): 4,
        (129, 133): 1,
        (144, 146): 20,
        (208, 209): 3,
        (240, 248): 17,
    }
    for (i, j), v in forced.items():
        assert difference(i, j) == {v}
    assert difference(112, 144) == {5, 16} and difference(160, 162) == {2, 11}

    def groups_seen(g):
        return len({tuple(t.get(v, b"") for v in sorted(g)) for t in full})

    options = {
        (a, b): groups_seen([*forced.values(), a, b]) for a in [2, 11] for b in [5, 16]
    }
    assert [x for x, k in options.items() if k == 256] == [(2, 5)]
    print("Additional choices and joint counts", options)

    def prices(rows):
        # exp(256 S') under the direction favouring the grant at 9.
        size = Counter(rows)
        out = Fraction(1)
        for i, x in enumerate(rows):
            out *= Fraction(size[x]) ** (-1 if i & 2 else 1)
        return len(size), out

    for c, g in groups.items():
        words = [tuple(t.get(k, b"") for k in g) for t in full]
        ticks = [tuple(map(len, w)) for w in words]
        doors = [tuple((x.count(0), x.count(1), x.count(2)) for x in w) for w in words]

        def refine(rows):
            return [
                (row, b"\x02\x01" in t.get(1, b""))
                for row, t in zip(rows, full, strict=True)
            ]

        assert (
            prices(words) == prices(refine(ticks)) == prices(refine(doors)) == (256, 1)
        )
        assert prices(ticks) == ((251, 4) if c == 0 else (254, Fraction(1, 16)))
        assert prices(doors) == ((253, 64) if c == 0 else (256, 1))
        if c in [0, 3]:
            print(
                "Centre",
                c,
                "totals, per door, complete",
                prices(ticks),
                prices(doors),
                prices(words),
            )
        if c == 0:
            ties = [
                (i, j) for i, j in combinations(range(256), 2) if doors[i] == doors[j]
            ]
            assert ties == [(128, 132), (129, 133), (136, 140)]
            assert all(i % 16 & 2 == 0 and j % 16 & 2 == 0 for i, j in ties)
            assert {full[i][1] for i, j in ties} == {bytes((0, 2, 1))}
            assert {full[j][1] for i, j in ties} == {bytes((1, 2, 0)), bytes((0, 1, 2))}
            # Reporting only the first slot fails.
            assert (
                prices(
                    [(x, t.get(1, b"")[:1]) for x, t in zip(doors, full, strict=True)]
                )[0]
                < 256
            )
    print("All ten groups resolve 256 histories with one local bit beyond the ticks.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
