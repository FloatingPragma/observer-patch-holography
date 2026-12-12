"""Compute finite Shannon contrasts directly, including the control alphabets."""

from collections import Counter
from itertools import product
from math import fsum, isclose, log

from model.candidate_laws.reciprocal_seam.openwave.experiments.enclosing_survey import (
    slopes,
)


def entropy(t, B, C):
    counts = [Counter() for _ in range(6)]
    for k, b, c in product(range(3), range(7), range(7)):
        if k == 0 and b:
            continue
        q = "0+++0--"
        loads = "0111112"
        price = (1 + t * B[b]) * (1 + t * C[c])
        for group, record in zip(
            counts,
            [
                "",
                loads[c] if k != 2 else loads[b],
                loads[b] + loads[c],
                q[b] + q[c],
                q[b] + loads[b] + q[c] + loads[c],
                str(b) + str(c),
            ],
            strict=True,
        ):
            group[k, record] += price
    total = sum(counts[0].values())
    return counts[0][0, ""] / total, [
        -fsum(n / total * log(n / total) for n in group.values()) for group in counts
    ]


def test_finite_differences():
    data = slopes.run()
    for scenario, B, C in (
        ("calibrated", [64, 0, 0, 0, -64, 68, -68], [97, 0, 0, 0, -97, 101, -101]),
        ("vacancy_bias", [1] + [0] * 6, [0] * 7),
        ("neutral_exchange", [1, 0, 0, 0, -1, 0, 0], [0] * 7),
    ):
        t = 1e-5 / max(B + C)
        x, a = entropy(t, B, C)
        y, b = entropy(-t, B, C)
        for left, right, reader in zip(a, b, data[scenario].values(), strict=True):
            assert isclose(
                (left - right) / (x - y), reader["nats_per_hexagon"], abs_tol=2e-8
            )


def test_compensated():
    result = slopes.neutral_control()
    a, b, c = result["banks"]
    assert [r["accepted"] for r in (a, b, c)] == [735] * 3
    assert [r["offers"] for r in (a, b, c)] == [1032, 1029, 1026]
    assert [r["x"] for r in (a, b, c)] == ["47/735", "1/15", "17/245"]
    assert all(r["mean_work"] == "8273/504" for r in (a, b, c))
    assert a["joint_charges"] == b["joint_charges"] == c["joint_charges"]
    assert a["singles"] == b["singles"] == c["singles"]
    assert result["readers"]["mask"]["nats_per_hexagon"] > 1.9
    assert result["readers"]["catalog_5"]["nats_per_hexagon"] == 0


def test_joint_grounding_and_scope():
    rows = slopes.run()
    sharp = rows["calibrated"]
    joint = sharp["catalog_5_and_charge"]
    assert joint["groups"] == 55
    assert joint["variance"] == sharp["outside"]["variance"]
    assert 0 < joint["nats_per_hexagon"] < log(7) / 4
    assert sharp["charge"]["variance"] == sharp["mask"]["variance"]
    assert sharp["charge"]["nats_per_hexagon"] != sharp["mask"]["nats_per_hexagon"]
    assert rows["neutral_exchange"]["catalog_5_and_charge"]["log_coefficients"] == {
        "3": "3/7"
    }
    assert rows["vacancy_bias"]["catalog_5_and_charge"]["log_coefficients"] != {
        "3": "3/7"
    }
