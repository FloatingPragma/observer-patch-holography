"""Reduce the separate cold receiver and joint endpoint records from raw counts."""

import gzip
from itertools import product
import json
from math import isclose
from pathlib import Path

from model.candidate_laws.mamenas_visser.openwave.observer_atlas.smart_batch.records import (
    radius,
)

RECEIPT = Path(__file__).with_name("records.json.gz")


def count_triplets(cube):
    return sum(n for plane in cube for line in plane for n in line)


def pairing(cubes, key):
    equal = []
    uncertainty = []
    for cube in cubes:
        total = count_triplets(cube)
        if key == "home":
            hits = sum(cube[m][m][k] for m, k in product(range(3), repeat=2))
        else:
            hits = sum(cube[m][h][m] for m, h in product(range(3), repeat=2))
        equal.append(hits / total)
        uncertainty.append(radius(total))
    mid = (sum(equal) - 1) / 3
    width = sum(uncertainty) / 3
    return [max(0, mid - width), min(1, mid + width)]


def test_readers_account_for_every_start_and_thermal_level():
    data = json.loads(gzip.decompress(RECEIPT.read_bytes()))
    for station in data["stations"]:
        calibrations = station["source_level_then_sign_and_final_donor_receiver_levels"]
        for level, rows in enumerate(calibrations):
            assert count_triplets(rows) == 2**28
            assert all(
                d + w == level
                for bank in rows
                for d, w in product(range(3), repeat=2)
                if bank[d][w]
            )
        for arm, records in station["arms"].items():
            closed = [0] * 4
            sums = [0] * 3
            for event in records["terminal"]:
                raw = event["cold_receiver_and_endpoint_tags"]
                word = event["route_word"]
                gateway, meter = event["gateway_and_receiver_signs"]
                assert event["route_link_and_meter_reset_rungs"] == (
                    *word,
                    -1,
                    gateway,
                    meter,
                ).count(-1)
                for b, read in enumerate(raw):
                    for k, cube in enumerate(read):
                        n = count_triplets(cube)
                        closed[b] += n
                        sums[k] += n
                condition = [b[2] for b in raw]
                if gateway:
                    work = event["highest_work_reading"]
                    assert (
                        work["work_interval"]
                        == station["clock_calibrations"]["receiver_upper"]["interval"]
                    )
                    for partner in ("home", "link"):
                        assert pairing(condition, partner) == work[partner]["interval"]
                else:
                    assert arm == "gateway_parked"
                    assert sum(map(count_triplets, condition)) == 0
            for _, failed in records["stopped"]:
                closed = [n + f for n, f in zip(closed, failed, strict=True)]
            assert closed == [data["starts"]] * 4
            estimate = (sums[1] + 2 * sums[2]) / sum(sums)
            width = radius(sum(sums), 2)
            assert all(
                isclose(x, y, abs_tol=1e-15)
                for x, y in zip(
                    records["mean_work_in_rungs"],
                    [estimate - width, estimate + width],
                    strict=True,
                )
            )

        def difference(first, second):
            lo, hi = station["arms"][first]["mean_work_in_rungs"]
            near, far = station["arms"][second]["mean_work_in_rungs"]
            return lo - far, hi - near

        lo, hi = difference("occupied", "gateway_parked")
        assert 0 < lo <= 1 / 8 <= hi
        lo, hi = difference("occupied", "link_copied")
        assert lo <= 0 <= hi
