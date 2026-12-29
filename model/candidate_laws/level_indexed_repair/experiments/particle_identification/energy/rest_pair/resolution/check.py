"""Resolution of sharp saved-work prices, pooled means, and two-sided comparisons."""

from fractions import Fraction
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
UNIT = 511  # keV per battery grant, the permitted OW-02 anchor
PROTON = (938_250, 938_350)
NEUTRON = (939_550, 939_650)
BINS = (PROTON, NEUTRON)


def grid_inside(copies, bounds):
    """Count thresholds strictly inside a rounding bin, in units of one grant."""
    low, high = bounds
    return range(low * copies // UNIT + 1, (high * copies - 1) // UNIT + 1)


def first_common_pool(points_per_bin):
    for copies in range(1, 10):
        grids = [grid_inside(copies, bounds) for bounds in BINS]
        if all(len(grid) >= points_per_bin for grid in grids):
            return copies, [tuple(grid) for grid in grids]
    raise AssertionError("No qualifying pool through nine")


def variance(values):
    mean = Fraction(sum(values), len(values))
    return sum((value - mean) ** 2 for value in values) / len(values)


def compare_archived_receipts():
    """Project completed, verified independent runs onto W and its downstream witness."""
    reader = run_path(str(HERE.parent / "endpoint.py"))
    test_reset = run_path(str(HERE.parent / "reset.py"))["verify"]
    panels = reader["load"](HERE.parent / "reset.json.gz")
    test_reset(panels)
    for panel in panels:
        roster = {int(key): value for key, value in panel["roster"].items()}
        costs = {}
        for key, row in panel["tests"]["flight"].items():
            bids = []
            for bid, (offer, close, _) in enumerate(row["tests"]):
                paid = (row["probe"], offer, close)
                clock = reader["incoming"](roster, reader["W"], *paid)
                witness = reader["incoming"](roster, reader["PAYEE"], *paid)
                assert clock in ([reader["K"]], [reader["M"], reader["K"]])
                assert witness == ([reader["W"]] if len(clock) == 2 else [])
                if witness:
                    bids.append(bid)
            # Two probe grants, one closing grant, two restoration grants.
            costs[key] = min(bids) + 5

        def savings(keys):
            return tuple(costs[""] - costs[key] for key in keys)

        singles = savings(("A", "B", "A", "B"))
        mixed = savings(("", "AB", "A", "B"))
        assert singles == (1, 1, 1, 1)
        assert mixed == (0, 2, 1, 1)
        assert sum(singles) == sum(mixed) == 4
        assert variance(singles) == 0 and variance(mixed) == Fraction(1, 2)
        assert sum(costs[""] - x for x in singles) == 24
        assert sum(costs[""] - x for x in mixed) == 24
    print("Four records cost 24 on both schedules. Individual savings differ.")


def check_resolution():
    for bounds, nearest, error in zip(BINS, (1836, 1839), (-104, 129), strict=True):
        center = sum(bounds) // 2
        assert round(Fraction(center, UNIT)) == nearest
        assert UNIT * nearest - center == error
        assert not grid_inside(1, bounds)
    # Every common additive offset cancels. Even if the anchor itself were
    # rounded to the nearest keV, adjacent gap candidates miss these bounds.
    gap_low = NEUTRON[0] - PROTON[1]
    gap_high = NEUTRON[1] - PROTON[0]
    assert (gap_low, gap_high) == (1200, 1400)
    assert 2 * Fraction(1023, 2) < gap_low < gap_high < 3 * Fraction(1021, 2)

    assert first_common_pool(1) == (4, [(7345,), (7355,)])
    for total, bounds in zip((7345, 7355), BINS, strict=True):
        value = Fraction(total * UNIT, 4)
        assert bounds[0] < value < bounds[1]
        low, remainder = divmod(total, 4)
        prices = [low] * (4 - remainder) + [low + 1] * remainder
        assert remainder in (1, 3)
        assert sum(prices) == total and variance(prices) == Fraction(3, 16)

    count, ranges = first_common_pool(2)
    assert (count, ranges) == (9, [(16525, 16526), (16548, 16549)])
    print("Single-target signed errors (keV): -104, +129.")
    print("First common exact-mean grid: 4 copies, totals 7345 and 7355.")
    print("First common strict bracket grid:", count, "copies,", ranges)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check_resolution()
    compare_archived_receipts()
