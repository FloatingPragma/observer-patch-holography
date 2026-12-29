"""Test a positive work calibration on a common contact before using it for mass."""

from fractions import Fraction as F
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
RETURN = runpy.run_path(str(HERE.parent / "read.py"))
CAL = RETURN["PRIOR"]


def main():
    held = CAL["load"](HERE / "books.json.gz")
    old = CAL["load"](HERE.parent / "books.json.gz")
    ring, rim = held["ring"], held["rim"]
    assert ring == old["ring"] and rim == old["rim"]
    sites = ring + rim
    signed = RETURN["effective_meter"](sites)
    left, right = ring[2:4]
    row = held["cases"]["common/0"]
    history = RETURN["contacts"](row, held["roster"])
    [cut] = [i for i, event in enumerate(history) if event[:2] == (left, right)]
    result = []
    for name, g in (
        ("all", [F(1)] * 12),
        ("positive tasks", [(1 + q) / 2 for q in signed]),
        ("negative tasks", [(1 - q) / 2 for q in signed]),
    ):
        # Each complementary work score counts real savings across a fixed subset
        # of the three equally enrolled terminal tasks. A deposit saves all three.
        for i, signs in enumerate(CAL["TASKS"]):
            n = (
                3
                if name == "all"
                else signs.count(1 if name == "positive tasks" else -1)
            )
            assert g[6 + i] == F(n, 3)
        for src in (0, 3):
            returned = old["cases"][f"return/{src}"]
            receipts = RETURN["contacts"](returned, old["roster"])
            inventory, _ = CAL["track"](returned, old["roster"], sites, g)
            positions = [ring[src], *(v for _, v, _ in receipts)]
            assert inventory == [({u: g[src]}, {u: 1}) for u in positions]
        observed, _ = CAL["track"](row, held["roster"], sites, g)
        assert observed[cut] == ({left: g[0]}, {left: 1})
        after, extra = observed[cut + 1]
        assert extra == {right: 1}
        assert set(after) <= {left, right}
        reading = (g[0], g[3], after.get(left, 0), after[right])
        result.append(reading)
        print(name, "returns, payer residue, recipient:", *(str(v) for v in reading))
    assert result == [
        (1, 1, 0, 1),
        (F(2, 3), F(1, 3), F(1, 3), F(1, 3)),
        (F(1, 3), F(2, 3), -F(1, 3), F(2, 3)),
    ]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
