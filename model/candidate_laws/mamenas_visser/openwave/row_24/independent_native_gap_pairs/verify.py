"""Independently check the observed clock and joined release records."""

import gzip
from itertools import combinations_with_replacement, product
import json
from math import atan2, isclose, log, sqrt
from pathlib import Path


def main():
    receipt = Path(__file__).with_name("records.json.gz")
    data = json.loads(gzip.decompress(receipt.read_bytes()))
    catalogue = data["clock_catalogue"]
    recorded = catalogue["clocks"]
    times = data["clock_starts"]
    allowance = 4 * (sqrt(log(2 * 65536 / 0.01) / (2 * times)) + 2e-12)
    minimum = []
    for station in range(2):
        intervals = [[], []]
        for key, reports in recorded.items():
            setting = reports[station]
            quadratures = setting["signed_quadratures"]
            assert all(sum(x) == times for x in quadratures)
            x, y = ((a - b) / times for a, b in quadratures)
            phi = atan2(y, x)
            low, high = setting["gap"]
            assert isclose(low, phi - allowance) and isclose(high, phi + allowance)
            side = int(key[0])
            intervals[side] += [setting["gap"], [2 * low, 2 * high]]
        closest = float("inf")
        checked = 0
        for ((la, ha), (lb, hb)), (lm, hm) in product(
            combinations_with_replacement(intervals[0], 2), intervals[1]
        ):
            gap = max(la + lb - hm, lm - ha - hb)
            assert gap > 0
            closest = min(closest, gap)
            checked += 1
        assert checked == catalogue["indexed_comparisons"]
        minimum.append(closest)
    assert all(isclose(x, y, abs_tol=1e-13) for x, y in zip(
        minimum, catalogue["independent_minimum_separations"], strict=True
    ))
    release = data["joined_release"]
    for key, report in release["books"].items():
        assert all(sum(bank) == data["release_starts"] for bank in report["fresh_draws"])
        detected = [False]
        for _, labels, charge, work in report["words"]:
            selected, = [j for j, label in enumerate(labels) if label >= 3]
            assert charge == int(selected == 2)
            assert work == [labels[selected] % 3 - 2, *(x if x < 3 else 0 for x in labels)]
            detected.append(bool(charge and work[0] < 0 and work[1] and work[2]))
        assert report["joint_draws"] == [
            sum(n for n, yes in zip(bank, detected, strict=True) if yes)
            for bank in report["fresh_draws"]
        ]
        if any(detected):
            assert key.endswith("retained")
            assert report["smallest_absolute_work_lower_bound"] > 0
    print("Verified 7,200 two-clear sums per station and every joint-event decoder.")


if __name__ == "__main__":
    main()
