"""Bound the part of the six-corner door response outside two contacts."""

from fractions import Fraction as F
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
lab = run_path(str(HERE / "read.py"))
ring, outer, peers = (lab[name] for name in ("RING", "EXT", "peers"))
X, L, A, B, O, R = ring


def controls():
    return (
        ((-3, -4, F(-19, 4), -6, -9, -4), (3, 5)),
        (tuple(F(n, 7) for n in (-21, -30, -39, -48, -57, -26)), (F(9, 7), F(31, 7))),
        ((-3, -6, -3, -3, -3, -2), (3, 1)),
        (tuple(F(n, 12) for n in (-36, -64, -73, -72, -60, -32)), (F(7, 3), F(7, 3))),
        # Also keep the three tied exterior counters, L and R integer.
        ((-3, -6, F(-27, 4), -6, -3, -2), (3, 3)),
    )


def measure(corners, counts):
    outside = [3 * corners[i] - corners[i - 1] - corners[(i + 1) % 6] for i in range(6)]
    assert corners[0] == -3 and outside[0] == -1 and outside[-1] == 0
    assert all(40 * value == sum(a * n for a, n in zip(outside, row, strict=True))
               for value, row in zip(corners, counts, strict=True))
    return dict(zip(ring + outer, (*corners, *outside), strict=True))


def bills(series, record, h, backwards):
    order = (X, *ring[:0:-1]) if backwards else ring
    tickets = series["path"]
    if tickets:
        assert [row[:2] for row in tickets] == [
            [order[i], order[(i + 1) % 6]] for i in range(6)
        ]
    first = record["admitted"]
    final = record["steps"][5]["after"] if tickets else record["clear"]
    changes = []
    for u in order:
        def price(field, cut):
            return lab["cash_value"](u, series[field][str(u)], cut, h, changed_doors=backwards)
        changes.append(price("final", final) - price("initial", first))
    if not tickets:
        assert not any(changes)
        return None
    assert changes == [h[u] - h[order[(i + 1) % 6]] for i, u in enumerate(order)]
    return changes[:4]


def verify():
    data = lab["load"](HERE / "books.json.gz")
    reverse = lab["load"](HERE / "reversed.json.gz")
    old = lab["load"](lab["CATCH"] / "moving_charge.json.gz")["rows"]
    lab["main"]()
    assert reverse.keys() == data["rows"].keys() <= old.keys()
    # Compare every local assay field, including the opening counters.
    # Only the upstream digest on the reversed mount is outside that test.
    for shots in (data["rows"], reverse):
        baseline = shots[f"-1/flight/{X}"]
        for sense in (-1, 1):
            for case in ("last", "flight"):
                shot = shots[f"{sense}/{case}/{X}"]
                assert shot.keys() == baseline.keys()
                assert all(shot[k] == baseline[k] for k in shot if k != "prefix")
    assert len({row["prefix"] for row in reverse.values() if row["path"]}) == 3
    for i, u in enumerate(ring):
        opposite = ring[(i + 3) % 6]
        assert opposite not in peers(u) and not set(peers(u)).intersection(peers(opposite))
    counts = [lab["batch"](data["standards"][str(i)], i) for i in ring]
    reference = lab["calibrate"](data["standards"])
    for index, (corners, expected) in enumerate(controls()):
        h = measure(corners, counts)
        if index == 0:
            assert h == reference
        if index == 4:
            assert h[L] % 3 == 0 and h[R] % 3 == 1
            assert len({h[i] for i in outer[1:4]}) == 1
        hits = 0
        for key, row in data["rows"].items():
            f = bills(row, old[key], h, False)
            b = bills(reverse[key], old[key], h, True)
            if f is None:
                assert b is None
                continue
            hits += 1
            assert 4 * f[0] + sum(f[1:]) == 9
            assert b[1] - 2 * b[0] == 3 and 2 * f[0] + b[1] == 7
            assert (max(map(abs, f)), max(map(abs, b))) == expected
        assert hits == 4 and len(reverse) == 8
    return "Four moving pairs, four controls, five gain assignments."


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(verify())
