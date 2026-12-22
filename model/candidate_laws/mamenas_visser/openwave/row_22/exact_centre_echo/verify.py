"""Check the deposited integer enclosures and complete work lamps independently."""

import gzip
from hashlib import sha256
from itertools import chain, product
import json
from math import atan2, pi, sqrt
from pathlib import Path

from ..work_compatible_centre.verify import contrast, phase_interval, ready_lamps
from ..protected_native_centre.verify import radius, rate_interval

HERE = Path(__file__).resolve().parent


def rectangle(left, right):
    points = [a * b for a, b in product(left, right)]
    return min(points), max(points)


def square(x):
    a, b = x
    return (0 if a <= 0 <= b else min(a * a, b * b), max(a * a, b * b))


def all_pairs(left, right):
    # Independently check the unsigned necessary equation y²=3x².
    # All products have the same scale, so no division or rounding enters.
    closest = None
    for i, (p, q, _) in enumerate(left):
        for j, (r, s, _) in enumerate(right):
            pr, qs = rectangle(p, r), rectangle(q, s)
            ps, qr = rectangle(p, s), rectangle(q, r)
            x = square((pr[0] - qs[1], pr[1] - qs[0]))
            y = square((ps[0] + qr[0], ps[1] + qr[1]))
            low, high = y[0] - 3 * x[1], y[1] - 3 * x[0]
            assert low > 0 or high < 0, (i, j, low, high)
            distance = max(low, -high)
            if closest is None or distance < closest:
                closest = distance
    return closest


def tally(bank, starts, copied=False):
    fills = bank["initial_bookings"]
    expected = min(sum(fill[5:]) for fill in fills)
    assert all(sum(fill) == starts for fill in fills)
    assert bank["unused_slots"] == [sum(fill[5:]) - expected for fill in fills]
    n = bank["accepted"]
    assert n + bank["total_rung_failures"] == expected
    assert abs(n / expected - 0.5) <= radius(expected)
    for q in bank["counts"]:
        leaves = chain.from_iterable(chain.from_iterable(q))
        assert sum(chain.from_iterable(leaves) if copied else leaves) == n


def verify(data):
    assert (
        data["protocol_sha256"] == sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    )
    grid = data["grid"]
    lower, upper = data["sqrt3_grid"]
    assert 0 < lower < upper
    assert lower**2 < 3 * grid**2 < upper**2
    home = data["endpoints"]["home"]["enclosures"]
    assert len(home) == 513
    for offers, panel in data["placements"].items():
        moved = data["endpoints"][offers]["enclosures"]
        assert len(moved) == 513
        positive_margin = all_pairs(moved, home)
        ready = panel["ready_indices"]
        for input_, index in zip(data["logical_rungs"], ready, strict=True):
            assert data["terminal_rungs"][index] == input_
            assert input_[0] + input_[2] == input_[1] + input_[3] == 1
        print(
            f"{offers} offers, checked 263169 pairs, squared residual ≥{positive_margin / grid**4:.9g}"
        )
        for st in panel["stations"]:
            final = st["final"]
            copied = st["midpoint_copied"]
            nstarts = data["count_starts_per_fill"]
            for bank in final.values():
                tally(bank, nstarts)
            tally(copied, nstarts, copied=True)
            root_index = 2 if panel["root_sign"] == 1 else 3
            installed = ready_lamps(final["installed_target"], ready)
            target_lo, target_hi = phase_interval(installed)
            assert installed[root_index][1] == 0
            expected_root = panel["root_sign"] * 2 * pi / 3
            assert target_lo <= expected_root <= target_hi
            for name in ("forward", "protected"):
                active = ready_lamps(final[name], ready)
                lo, hi = phase_interval(active)
                assert lo <= panel["common_phase"] <= hi
                assert hi < target_lo or target_hi < lo
                assert abs(
                    sum(active[0]) / final[name]["accepted"]
                    - panel["all_zero_debit_weight"]
                ) <= radius(final[name]["accepted"])
                count = active[root_index][1]
                assert rate_interval(count, sum(active[root_index]))[0] > 0
            bare = ready_lamps(final["same_drive"], ready)
            assert bare[0][1] == 0
            clear = contrast(ready_lamps(final["clear"], ready))
            m = ready_lamps(final["forward"], ready)
            assert abs(clear - contrast(m)) > 0.5
            mc = ready_lamps(copied, ready, midpoint=True)
            error = 2 * radius(min(sum(b) for b in mc), span=2)
            value = contrast(mc)
            assert abs(value - complex(*panel["copied_prediction"])) <= error
            assert abs(value) + error < 0.75
            angle = atan2(contrast(m).imag, contrast(m).real)
            assert abs(contrast(m)) >= 1 - sqrt(2) * radius(
                min(sum(b) for b in m), span=2
            )
            print(
                f"  phase {angle:+.9f}, dark {m[root_index][1]}, "
                f"installed dark 0, copied visibility {abs(value):.6f}"
            )


if __name__ == "__main__":
    verify(json.loads(gzip.decompress((HERE / "records.json.gz").read_bytes())))
