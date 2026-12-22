"""Reduce the deposited controller counts without replaying the circuit."""

import json
from math import log, sqrt
from pathlib import Path


def exact_ledger(table, tally):
    return [
        sum(n * row[i] for n, row in zip(tally, table, strict=True)) / sum(tally)
        for i in range(5)
    ]


def mean_bounds(a, b, clock, width, error):
    levels = [a + factor * width * error for factor in (-1, 1)]
    corners = [level * gap for level in levels for gap in clock["interval"]]
    return min(corners) + b[0], max(corners) + b[1]


def envelopes(coherent, copied, clocks):
    av = []
    joint_error = 0
    for table, lab in (coherent, copied):
        tally = lab["joint_terminal_work"]
        av.append(exact_ledger(table, tally))
        joint_error += sqrt(log(2 * 65536 / 0.01) / (2 * sum(tally))) + 2e-12
    diff = [a - b for a, b in zip(*av, strict=True)]
    battery = mean_bounds(diff[0], (0, 0), clocks["matter"], 4, joint_error)
    return {
        label: mean_bounds(
            diff[1] + dump * diff[4],
            battery,
            clocks["switch"],
            1 + 8 * dump,
            joint_error,
        )
        for label, dump in (("recover", 0), ("dump", 1))
    }


def verify(data):
    checked = 0
    trials = data["original_starts_per_setting_and_station"]
    for placement in data["placements"].values():
        for hold in placement["held_work"].values():
            arms = hold["preparations"]
            for arm in arms.values():
                table = arm["terminal_labels"]
                for row in table:
                    debit, sink, cold, residual, signs, left, right = row
                    assert debit == cold + residual - 1 == left + right - 1
                    assert 0 <= sink <= 1 and 0 <= signs <= 8
                for station in arm["stations"]:
                    prefix = station["original_stops_and_received_prefixes"]
                    tally = station["joint_terminal_work"]
                    assert sum(prefix) == trials and sum(prefix[5:]) == sum(tally)
                    measured = exact_ledger(table, tally)
                    assert all(
                        abs(x - y) < 1e-12
                        for x, y in zip(
                            measured, station["observed_ledger"], strict=True
                        )
                    )
                    checked += 1
            for label in ("parked", "fixed", "paired"):
                first = arms[f"{label}_coherent"]
                second = arms[f"{label}_copied"]
                for i, clock in enumerate(data["clocks"]):
                    bounds = envelopes(
                        (first["terminal_labels"], first["stations"][i]),
                        (second["terminal_labels"], second["stations"][i]),
                        clock,
                    )
                    stored = hold["coherent_minus_copy_intervals"][label][i]
                    for mode, band in bounds.items():
                        assert all(
                            abs(a - b) < 1e-12
                            for a, b in zip(band, stored[mode], strict=True)
                        )
                        assert (
                            (band[0] > 0)
                            if label == "paired"
                            else (band[0] <= 0 <= band[1])
                        )
    return checked


if __name__ == "__main__":
    data = json.loads(Path(__file__).with_name("records.json").read_bytes())
    print(
        f"Verified complete controller energy and count denominators in {verify(data)} banks."
    )
