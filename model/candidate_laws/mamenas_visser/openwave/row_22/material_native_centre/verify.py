"""Decode the saved work and contact records without the generating instruments."""

import gzip
from hashlib import sha256
import json
from math import pi, sqrt
from pathlib import Path

from ..protected_native_centre.verify import radius, rate_interval

HERE = Path(__file__).resolve().parent

STANDARDS = {
    "marked": (1, 0, 0.25, 0.125),
    "clear_matched_work": (0, 0, 0.0625, 0.0625),
    "clear_posted_work": (0, 0, 0.0625, 0.0625),
    "orthogonal_marked_standard": (1, 2, 0.0625, 0.0625),
    "one_contact": (1, 0, 0.3125, 0.1875),
}


def ready(book, starts):
    fills = book["commissioning_counts"]
    assert len(fills) == 2 and all(sum(x) == starts for x in fills)
    available = [sum(x[5:]) for x in fills]
    joined = min(available)
    assert book["unused_slots"] == [x - joined for x in available]
    words = book["held_debit_counts"]
    assert sum(words) + book["total_rung_refusals"] == joined
    assert abs(sum(words) / joined - 0.5) <= radius(joined)
    for read in book["contact_counts"]:
        assert (
            sum(map(sum, read)) == words[-1]
            if isinstance(read[0], list)
            else sum(read) == words[-1]
        )
    return words[-1]


def pass_rate(book, positions):
    n = book["held_debit_counts"][-1]
    total = sum(book["contact_counts"][0][j] for j in positions)
    return total / n, rate_interval(total, n)


def contrast(book, positions, q):
    plus, minus = [
        sum(line[j] for j in positions) for line in book["contact_counts"][q]
    ]
    return (plus - minus) / (plus + minus), radius(plus + minus, span=2)


def validate_contact(record, arm, inputs):
    role, standard, _, _ = STANDARDS[arm]
    yes = []
    for j, (i, s, t, a, b, c, d) in enumerate(record["outcomes"]):
        u, _, v, _ = inputs[i]
        assert s in (-1, 1) and t in (-1, 1)
        assert a % 3 + b % 3 == u + standard
        assert c % 3 + d % 3 == v + standard
        assert a // 3 + b // 3 == c // 3 + d // 3 == role + 1
        if (s, t) == (1, 1) and (a, b, c, d) == (
            3 * role + u,
            3 + standard,
            3 * role + v,
            3 + standard,
        ):
            yes.append(j)
    assert yes == record["same_output_plusplus_indices"] and len(yes) == 2
    return yes


def verify(data):
    assert (
        sha256((HERE / "DESIGN.md").read_bytes()).hexdigest() == data["protocol_sha256"]
    )
    _, _, edge, mask = data["fixed_contact_appointment"]
    assert set(edge) == {1, 9} and mask == 0
    expect = data["rung_clock_angle"]
    for clock in data["independent_reference_calibration"]:
        assert all(
            bank["interval"][0] < expect < bank["interval"][1]
            for bank in clock["held_work_angles"]
        )
        for name, phase in (
            ("real_bypass", 0),
            ("positive_cyclic", 2 * pi / 3),
            ("negative_cyclic", -2 * pi / 3),
        ):
            assert clock[name]["interval"][0] <= phase <= clock[name]["interval"][1]
    for place, info in data["placements"].items():
        estimates = {}
        for arm, record in info["arms"].items():
            keep = validate_contact(record, arm, data["held_initial_words"])
            _, standard, predicted, fair_prediction = STANDARDS[arm]
            stats = {}
            for id_, bank in record["stations"].items():
                for experiment in bank.values():
                    ready(experiment, data["starts_per_fill"])
                direct, direct_ci = pass_rate(bank["material_only"], keep)
                fair, fair_ci = pass_rate(bank["fair_swap_stay"], keep)
                assert direct_ci[0] <= predicted <= direct_ci[1]
                assert fair_ci[0] <= fair_prediction <= fair_ci[1]
                for kept in (keep, *([j] for j in keep)):
                    base_y, error = contrast(bank["native_phase"], kept, 1)
                    assert abs(base_y) <= error
                    assert abs(base_y) + error < sqrt(3) / 2
                if arm == "one_contact":
                    rates = [pass_rate(bank["material_only"], [i])[0] for i in keep]
                    assert abs(rates[0] - rates[1]) > 0.15
                for sign in (-1, 1):
                    path = f"cyclic_address_{sign}"
                    if path in bank:
                        for q in bank[path]["contact_counts"]:
                            parked = bank["material_only"]["contact_counts"][0]
                            n, d = (
                                bank[path]["held_debit_counts"][-1],
                                bank["material_only"]["held_debit_counts"][-1],
                            )
                            for (plus, minus), base in zip(
                                zip(*q, strict=True), parked, strict=True
                            ):
                                assert abs((plus + minus) / n - base / d) <= radius(
                                    n
                                ) + radius(d)
                        y, error = contrast(bank[path], keep, 1)
                        assert abs(y - sign * sqrt(3) / 2) <= error
                        target = 2 if sign == 1 else 3
                        assert (
                            sum(
                                bank[path]["contact_counts"][target][1][j] for j in keep
                            )
                            == 0
                        )
                hold = bank["material_only"]["held_debit_counts"]
                stats[id_] = (
                    direct,
                    direct_ci,
                    fair,
                    fair_ci,
                    hold[-1] / sum(hold),
                    radius(sum(hold)),
                )
            estimates[arm] = stats
            values = " / ".join(
                f"{x[0]:.6f} ± {max(x[0] - x[1][0], x[1][1] - x[0]):.6f}"
                for x in stats.values()
            )
            print(
                f"{place} offers {arm}: returned {values} conditional on four ready debits"
            )
        for id_, marked in estimates["marked"].items():
            assert marked[1][0] > marked[3][1]
            for comparison in (
                "clear_matched_work",
                "clear_posted_work",
                "orthogonal_marked_standard",
            ):
                alternative = estimates[comparison][id_]
                assert marked[1][0] > alternative[1][1]
                if comparison != "clear_posted_work":
                    assert abs(marked[4] - alternative[4]) <= marked[5] + alternative[5]


if __name__ == "__main__":
    verify(json.loads(gzip.decompress((HERE / "records.json.gz").read_bytes())))
