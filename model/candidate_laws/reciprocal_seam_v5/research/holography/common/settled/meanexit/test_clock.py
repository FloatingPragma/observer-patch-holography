from fractions import Fraction as F
from math import cos, pi, sqrt

import pytest
from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.meanexit import (
    clock as c,
)


def test_replay():
    assert c.render() == (c.HERE / "readings.json").read_text()


def test_holds_drift_and_boundary_marks():
    for left, right in ((F(1, 4), F(1, 4)), (F(1, 4), F(1, 2)), (F(1, 3), F(1, 3))):
        probe = [c.ports(left, right)] * 2
        for scale in [F(4, 5), F(5, 6), F(9, 10)]:
            result = c.exits(probe, scale)
            for col in (0, 1):
                p = [int(col == 0), result[0][col], result[1][col], int(col == 1)]
                for j in (1, 2):
                    assert (
                        p[j]
                        == p[j] * (1 - left - right)
                        + (left * p[j - 1] + right * p[j + 1]) / scale
                    )
            if left != right:
                assert sum(result[0]) != sum(result[1])
            else:
                assert sum(result[0]) == 1 / (2 * scale - 1)
                assert c.radius2(result[0]) == (2 * scale - 1) ** 2 * (1 + scale) / 2


def test_endpoints_and_pole():
    uniform = [c.ports(F(1, 4), F(1, 4))] * 2
    assert c.exits(uniform, F(1))[0] == (F(2, 3), F(1, 3))
    for x in (F(1, 2), F(2, 5)):
        with pytest.raises(ValueError):
            c.exits(uniform, x)
    with pytest.raises(ValueError):
        c.ports(0, 0)


def test_echoes_independent_path_products():
    for reverse in (False, True):
        rows = c.echoes(reverse)
        assert [j for _, _, j, _ in rows] == [1, 2, 3]
        assert [p for _, _, _, p in rows] == [F(1, 8), F(1, 32), F(1, 64)]


def test_optical_minimax_and_controls():
    tests = [c.ratio(cos(phi)) for phi in (0.2, 0.4, 0.6, pi / 4, 1)]
    assert tests == sorted(tests)
    for r in [F(1), F(5, 4), F(9, 7), F(7, 4), F(11)]:
        times = [r, r + 1, 2 * r + 1]
        err = (r - 1) / (1 + 2 * r)
        assert [x * (1 - 2 * err) for x in times] == [1 + err, 2 - err, 3]
        signed_err = (r - 1) / (2 * (r + 1))
        assert [x * 2 / (1 + r) - signed_err for x in times] == [
            1 + signed_err,
            2 - signed_err,
            3 + signed_err,
        ]
        extra = [r - 1, r - 1, 0]
        assert [x + 2 * (1 - r) + b for x, b in zip(times, extra, strict=True)] == [
            1,
            2,
            3,
        ]
    assert c.ratio(1 / sqrt(2)) > c.ratio(4 / 5) > 1


def test_source_clock_predicts_exit_without_terminal_identity():
    import json
    from math import acos, sin, tan

    from model.candidate_laws.reciprocal_seam_v5.research.holography.common.settled.meanexit import (
        local,
    )

    data = json.loads((c.HERE / "readings.json").read_text())[
        "source_appointment_comparison"
    ]
    for key in ("guide", "fork"):
        for left, pos, right, mean, variance, hw, minus, plus, g, dg in data[key]:
            u, v = local.lengths(F(g), F(dg))
            y = acos(24 / 25) / 2
            assert (
                abs(
                    float(F(mean)) * tan(y)
                    - 2 * sin(u * y) * sin(v * y) / sin((u + v) * y)
                )
                < 1e-12
            )
            assert abs(float(F(hw)) - float(F(mean)) / 7) < 1e-12
            assert F(variance) >= 0
    assert local.lengths(F(3, 2), F(1)) == (1, 3)
    assert local.lengths(F(3), F(11)) == (2, 6)
    assert local.lengths(F(3), F(8)) == (3, 3)
    assert local.prediction(2, 6, F(50, 49)) != local.prediction(3, 3, F(50, 49))
