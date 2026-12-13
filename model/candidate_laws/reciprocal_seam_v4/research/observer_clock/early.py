"""Two strict pairs. Compare the exact transfer formula with independent local matrices."""

from math import hypot, sin, pi, sqrt
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ..common_source.price import calibrate
from ..free_records.box import cli
from ..repair_geometry.geometry import charts


def transfer(square_change, g, unit):
    w = hypot(g, square_change * unit / 2)
    return (g * sin(w) / w) ** 2


def losses(g, unit):
    # q at site 6, with the opposite weak member at 3.
    follow = []
    for q in (0, -3):
        first = transfer(q * q - 1, g, unit)
        second = transfer(4 - (2 + q) ** 2, g, unit)
        follow.append(first * second)
    return transfer(9, g, unit), follow


def companion():
    # Basis (L,U) and (U,L) in order 0,9. Relative flux is part of each branch.
    h = np.diag([0, 9 / 108]) + pi / 4 * np.array([[1, -1], [-1, 1]])
    u = expm(-1j * h)
    minus = np.array([1, -1]) / sqrt(2)
    plus = np.array([1, 1]) / sqrt(2)
    return dict(
        transition=(abs(u) ** 2).tolist(),
        coherent_class=(abs(u @ minus) ** 2).tolist(),
        coherent_odd=float(abs(minus @ u @ minus) ** 2),
        coherent_even=float(abs(plus @ u @ minus) ** 2),
        marked_initial_class=(abs(u) ** 2 @ np.array([0.5, 0.5])).tolist(),
        marked_odd=float(np.linalg.norm(minus @ u) ** 2 / 2),
    )


def read(mounted=False):
    _, _, chart = charts(mounted)
    group = json.loads(Path(__file__).with_name("groups.json").read_bytes())
    tagged = json.loads(Path(__file__).with_name("charged.json").read_bytes())
    assert chart["manifest_sha256"] == group["manifest"] == tagged["manifest"]
    meter = calibrate()
    lost, broken = losses(meter["g"], meter["unit"])
    same = 1 - lost
    either = [1 - p for p in broken]
    retain = [same * x for x in either]
    expected = [1, same, sum(retain) / 2]
    for row, survey, control in zip(
        chart["layouts"], group["layouts"], tagged["layouts"], strict=True
    ):
        contacts = [
            {tuple(row["edges"][j]) for j in layer} for layer in row["layers"][:2]
        ]
        assert contacts[0] in ({(0, 9), (6, 8), (4, 5)}, {(0, 9), (6, 8)})
        assert contacts[1] == {(0, 1), (3, 6)}
        for p in survey["placements"]:
            assert p["peer"] == 9 or [0, 1, 9] in p["triples"]
        for i, p in enumerate(expected):
            for key in ("N", "P"):
                assert abs(survey["readings"][i][key]["any_match"] - p) < 2e-12
                np.testing.assert_allclose(
                    control["profile"][i][key]["matched_one_weak_each"],
                    p,
                    atol=2e-12,
                    rtol=0,
                )
    c = companion()
    assert abs(c["transition"][0][0] - same) < 2e-12
    return dict(
        manifest=chart["manifest_sha256"],
        measurement=meter,
        site_six_charges=[0, -3],
        class_change=lost,
        second_group_loss=broken,
        original_class_and_groups=retain,
        either_class_and_groups=either,
        equal_weight=expected,
        first_companion=c,
    )


if __name__ == "__main__":
    cli(read, __file__)
