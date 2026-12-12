"""Cross-checks with fixed hardware. Read new detector records on every run."""

import json
from itertools import product
import pytest

from model.candidate_laws.reciprocal_seam.openwave.experiments.static_exterior import (
    ball,
    order,
    ports,
    ring,
)


@pytest.mark.collider
def test_order():
    report = order.run()
    assert report == json.loads((order.HERE / "order.json").read_text())
    count = 0
    for case in report["cases"]:
        for panel in case["panels"]:
            count += len(panel["readings"]) * 2
            assert panel["minimum_counter"] > 1000 * report["trigger"]
            times = {(i, j): p[0] for i, j, p, q in panel["readings"] if p[0] == q[0]}
            orders = {
                tuple(times[i, a] < times[i, b] for i in case["anchors"])
                for pair in case["pairs"]
                for a, b in (pair, pair[::-1])
            }
            assert orders == set(product((False, True), repeat=4))
    assert count == 456


def test_round_control():
    # Four equal-rate receivers forming a regular tetrahedron.
    # A direction and its opposite never beat each other at all four.
    vertices = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]
    words = set()
    for d in product(range(-3, 4), repeat=3):
        scores = [sum(a * b for a, b in zip(d, v, strict=True)) for v in vertices]
        if 0 not in scores:
            words.add(tuple(x > 0 for x in scores))
    assert len(words) == 14
    assert set(product((True, False), repeat=4)) - words == {(True,) * 4, (False,) * 4}


@pytest.mark.collider
def test_angular_and_symmetric():
    report = ports.experiment()
    assert report == json.loads((ports.HERE / "ports.json").read_text())
    assert [row["rank"] for row in report["copies"]] == [2, 2, 2, 3, 1]
    assert len({str(r["all_attempts"]) for r in report["comparison"]["runs"]}) == 1
    assert report["held"] == 23100


def test_ball():
    report = ball.run()
    expected = report["forecast"]
    assert expected["release_a"] / expected["release_b"] == 2.25
    assert 0 < expected["rate"] < 1
    assert expected["echo"] > 2 * (ball.B - ball.A)
    assert (
        abs(
            expected["angle"]
            + expected["arrival_angle"]
            - ball.ANGLE
            - expected["bend"]
        )
        < 1e-12
    )


def test_phase_mixtures():
    result = ring.run()
    assert result == json.loads((ring.HERE / "ring.json").read_text())
    assert result["banks"] == 114
    charged = next(v["readings"] for v in result["display"] if v["q"] == -3)
    assert (
        charged["same"]["inward"]
        > charged["zero"]["inward"]
        > charged["reverse"]["inward"]
    )
    assert len({charged[k]["mobility"] for k in ("same", "zero", "reverse")}) == 1
