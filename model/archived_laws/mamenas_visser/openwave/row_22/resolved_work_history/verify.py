"""Decode the retained counts without importing the replay or its instruments."""

from hashlib import sha256
from itertools import product
import json
from math import log, sqrt
from pathlib import Path

HERE = Path(__file__).resolve().parent
PHASES = ("forward", "reverse")
BRANCHES = ((0, 1), (1, 0))


def radius(shots):
    return sqrt(log(2 * 65536 / 0.01) / (2 * shots)) + 2e-12


def vector(tally):
    if isinstance(tally, int):
        yield tally
        return
    for item in tally:
        yield from vector(item)


def check_denominator(record, starts):
    stopped = record["commissioning_counts"]
    accepted = record["accepted"]
    assert sum(stopped) == starts
    assert sum(stopped[5:]) == accepted
    tally = record["counts"]
    if len(tally) == 2 and all(
        isinstance(row, list) and len(row) == 3 for row in tally
    ):
        assert all(sum(row) == accepted for row in tally)
    else:
        assert sum(vector(tally)) == accepted


def work_visibility(calibrations):
    lower, upper = [], []
    for calibration in calibrations:
        accepted = calibration["accepted"]
        bins = [value / accepted for value in vector(calibration["counts"])]
        lower.append([max(0, x - radius(accepted)) for x in bins])
        upper.append([min(1, x + radius(accepted)) for x in bins])

    def overlap(pair):
        return sum(x * y for x, y in zip(*pair, strict=True))

    return (
        2 * overlap(lower) / sum(x * x for line in upper for x in line),
        min(1, 2 * overlap(upper) / sum(x * x for line in lower for x in line)),
    )


def work_ledger(record):
    counts = record["counts"]
    for m, a, n, b in product(range(3), range(5), range(3), range(5)):
        if counts[m][a][n][b]:
            assert (m - (2 - a), n - (2 - b)) in BRANCHES


def total_variation(x, y):
    differences = [
        abs(a / x["accepted"] - b / y["accepted"])
        for a, b in zip(vector(x["counts"]), vector(y["counts"]), strict=True)
        if a or b
    ]
    error = len(differences) / 2 * (radius(x["accepted"]) + radius(y["accepted"]))
    return sum(differences) / 2, error


def echo_visibility(arms, mode):
    signed_y = []
    uncertainty = []
    for phase in PHASES:
        _, bright, dark = arms[phase][mode]["counts"][1]
        ready = bright + dark
        signed_y.append((bright - dark) / ready)
        uncertainty.append(2 * radius(ready))
    return (signed_y[1] - signed_y[0]) / sqrt(3), sum(uncertainty) / sqrt(3)


def verify(data):
    starts = data["starts_per_station_and_setting"]
    assert (
        data["protocol_sha256"] == sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    )
    for placement, joint in data["placements"].items():
        print(placement, "offers", joint["keyed_half_return_offers"])
        for sweep, panel in joint["holds"].items():
            measured = []
            for station in panel["stations"]:
                arms = station["arms"]
                calibrated = station["sharp_input_work_histories"]
                for record in [
                    *calibrated,
                    *(record for arm in arms.values() for record in arm.values()),
                ]:
                    check_denominator(record, starts)
                for arm in arms.values():
                    work_ledger(arm["separate_batteries"])
                shared, shared_error = total_variation(
                    arms["forward"]["common_battery"], arms["reverse"]["common_battery"]
                )
                if sweep == "0":
                    assert shared <= shared_error
                else:
                    assert shared > shared_error
                for left, right in (
                    ("forward", "reverse"),
                    ("forward", "copied"),
                    ("scalar", "blank"),
                ):
                    tv, tv_error = total_variation(
                        arms[left]["separate_batteries"],
                        arms[right]["separate_batteries"],
                    )
                    assert tv <= tv_error
                scalar, scalar_error = total_variation(
                    arms["scalar"]["common_battery"], arms["blank"]["common_battery"]
                )
                assert scalar <= scalar_error
                unread, unread_error = echo_visibility(arms, "unread_echo")
                copied, copied_error = echo_visibility(arms, "copied_echo")
                low, high = work_visibility(calibrated)
                assert abs(unread - 1) <= unread_error
                assert low <= copied + copied_error and copied - copied_error <= high
                if sweep != "0":
                    assert unread - unread_error > copied + copied_error
                measured.append(
                    f"common TV {shared:.6f} ± {shared_error:.6f}, "
                    f"echo V {copied:.6f} ± {copied_error:.6f}, "
                    f"history forecast [{low:.6f}, {high:.6f}]"
                )
            print(f"  {sweep:>3} sweeps | " + " | ".join(measured))


if __name__ == "__main__":
    verify(json.loads((HERE / "records.json").read_text()))
