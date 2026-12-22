"""Read the raw joint tags and rung records as comparing observers would."""

import gzip
import json
from itertools import product
from pathlib import Path

from model.candidate_laws.mamenas_visser.openwave.observer_atlas.smart_batch.records import (
    radius,
)

RECEIPT = Path(__file__).with_name("records.json.gz")


def check_rungs(word, visits, mode):
    before = [4, 0, 0]
    for sign, visit in zip(word, visits, strict=True):
        initial, written, public, after = visit
        minus = int(sign == -1)
        assert initial == before
        assert written == [before[0] - minus, before[1], minus]
        assert public == minus
        assert after == (
            before if mode == "recover" else [written[0], before[1] + minus, 0]
        )
        before = after


def test_count_denominators_and_joint_comparisons():
    report = json.loads(gzip.decompress(RECEIPT.read_bytes()))
    for station in report["stations"]:
        for label, arm in station["arms"].items():
            mode = label.split("/")[1]
            accounting = [0] * 4
            arrivals = arm["arrivals"]
            assert {tuple(row["word"]) for row in arrivals} == set(
                product((1, -1), repeat=4)
            )
            for _, stopped in arm["face_stops"]:
                accounting = [a + b for a, b in zip(accounting, stopped, strict=True)]
            for word, rungs, stopped in arm["route_stays"]:
                check_rungs(word, rungs, mode)
                accounting = [a + b for a, b in zip(accounting, stopped, strict=True)]
            for row in arrivals:
                check_rungs(row["word"], row["ladder_records"], mode)
                rates = {"home": [], "link": []}
                widths = []
                for index, cube in enumerate(row["readings"]):
                    total = sum(n for plane in cube for line in plane for n in line)
                    accounting[index] += total
                    widths.append(radius(total))
                    rates["home"].append(
                        sum(cube[m][m][link] for m, link in product(range(3), repeat=2))
                        / total
                    )
                    rates["link"].append(
                        sum(cube[m][h][m] for m, h in product(range(3), repeat=2))
                        / total
                    )
                for endpoint, values in rates.items():
                    estimate = (sum(values) - 1) / 3
                    uncertainty = sum(widths) / 3
                    assert row[endpoint]["interval"] == [
                        max(0, estimate - uncertainty),
                        min(1, estimate + uncertainty),
                    ]
            assert accounting == [report["starts_per_basis_and_arm"]] * 4
