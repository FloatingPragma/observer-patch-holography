"""Check both integer composition certificates and the independent root lamps."""

import gzip
from hashlib import sha256
import json
from math import atan2, pi
from pathlib import Path

from ..exact_centre_echo.verify import all_pairs, tally
from ..protected_native_centre.verify import radius, rate_interval
from ..work_compatible_centre.verify import contrast, phase_interval, ready_lamps

HERE = Path(__file__).resolve().parent


def work_marginal_equal(a, b):
    limit = radius(a["accepted"]) + radius(b["accepted"])
    for rows_a, rows_b in zip(a["counts"], b["counts"], strict=True):
        for limb in range(2):
            work_a = zip(rows_a[0][limb], rows_a[1][limb], strict=True)
            work_b = zip(rows_b[0][limb], rows_b[1][limb], strict=True)
            for x, y in zip(work_a, work_b, strict=True):
                assert abs(sum(x) / a["accepted"] - sum(y) / b["accepted"]) <= limit


def verify(data):
    assert (
        data["protocol_sha256"] == sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    )
    assert set(data["orders"]) == {"half_order_swap", "return_commutator"}
    for route, panels in data["comparisons"].items():
        for name, panel in panels.items():
            near = data["word_bounds"][route][name]["diagonal_intervals"]
            home = data["word_bounds"]["home"][name]["diagonal_intervals"]
            assert len(near) == len(home) == 513
            bound = all_pairs(near, home)
            ready = panel["ready_rung_indices"]
            for inp, idx in zip(data["input_rungs"], ready, strict=True):
                assert data["rung_words"][idx] == inp
                assert inp[0] + inp[2] == inp[1] + inp[3] == 1
            choice = panel["sampled"]
            signed_root = choice["root"] * 2 * pi / 3
            root_index = 2 if choice["root"] == 1 else 3
            print(
                f"{route} offers, {name}: squared residual ≥{bound / data['grid'] ** 4:.8g}"
            )
            for st in panel["stations"]:
                ranges = st["final"]
                for meter in ranges.values():
                    tally(meter, data["starts_per_fill"])
                copied = st["midpoint_copied"]
                tally(copied, data["starts_per_fill"], copied=True)
                root_interval = None
                for source in ("marked", "clear"):
                    cyclic = ranges[f"cyclic_{source}_reference"]
                    park = ranges[f"park_{source}_reference"]
                    work_marginal_equal(cyclic, park)
                    reports = ready_lamps(cyclic, ready)
                    limits = phase_interval(reports)
                    assert limits[0] <= signed_root <= limits[1]
                    assert reports[root_index][1] == 0
                    if source == "marked":
                        root_interval = limits
                assert root_interval is not None
                ref_lo, ref_hi = root_interval
                same = ready_lamps(ranges["same_drive"], ready)
                assert same[0][1] == 0
                for conventional in ("forward", "protected"):
                    record = ranges[conventional]
                    lamps = ready_lamps(record, ready)
                    lo, hi = phase_interval(lamps)
                    assert lo <= choice["common_phase"] <= hi
                    assert hi < ref_lo or ref_hi < lo
                    assert abs(
                        sum(lamps[0]) / record["accepted"] - choice["all_zero_weight"]
                    ) <= radius(record["accepted"])
                    assert (
                        rate_interval(lamps[root_index][1], sum(lamps[root_index]))[0]
                        > 0
                    )
                retained = ready_lamps(ranges["forward"], ready)
                native = contrast(retained)
                clear = contrast(ready_lamps(ranges["clear"], ready))
                assert abs(native - clear) > 0.5
                midway = ready_lamps(copied, ready, midpoint=True)
                vis = contrast(midway)
                error = 2 * radius(min(sum(x) for x in midway), span=2)
                assert abs(vis - complex(*panel["copied_forecast"])) <= error
                assert abs(vis) + error < abs(native)
                print(
                    f"  phase {atan2(native.imag, native.real):+.9f}, "
                    f"dark {retained[root_index][1]}, cyclic dark 0 in both sectors, "
                    f"copied visibility {abs(vis):.6f}"
                )


if __name__ == "__main__":
    verify(json.loads(gzip.decompress((HERE / "records.json.gz").read_bytes())))
