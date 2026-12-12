"""Independent controls for the translated masks and shell reader."""

from fractions import Fraction as F
import json
from math import pi

from scipy.integrate import quad

from model.candidate_laws.reciprocal_seam.openwave.experiments.enclosing_survey import (
    read,
)


def test_optics_as_partitions():
    report = json.loads((read.HERE / "survey.json").read_text())
    for observed in report["panels"]:
        # Directly group the three corner labels into one singleton
        # and the complementary two sectors, independently of face IDs.
        for row in observed["menus"]:
            corners = set(row["sectors"])
            values = [int(k in corners) + 2 * int(bool(corners - {k})) for k in "YBC"]
            assert values == row["values"]
            assert F(row["deficit_slope"]) == F(sum(values) - 3 * values[0], 2)
        n = F(observed["delta_probability"])
        assert F(observed["regional_energy_change"]) == n * F(965, 84)
        assert observed["isotropic"] == "0"


def test_shell_control_by_quadrature():
    for case in read.controlled_shell()["cases"]:
        target = float(F(case["volume"]))
        lo, hi = case["mass_decimal"]

        def exact(m):
            value, error = quad(
                lambda r: 4 * pi * r * r / (1 - 2 * m / r) ** 0.5, 12, 15
            )
            assert error < 1e-8
            return value

        assert exact(lo) < target - 1e-5 and exact(hi) > target + 1e-5
        assert hi - lo < 4e-8


def test_weak_field_limits():
    # A uniform sphere deficit is distinct from a fixed lost area.
    for r in [3, 6, 12]:
        d = F(1, 32)
        m = d * r / (2 * (r * r + d))
        assert (1 - 2 * m / r) * (r * r + d) == r * r
        assert m > d * 2 * r / (2 * (4 * r * r + d))
    f = F(1, 1024)
    q = (1 - (1 - f) ** 3) / 2
    for w in [0, F(-1, 2), -1]:
        v2 = (1 + w) * q / (1 - 2 * q)
        assert 2 * v2 * (1 - f) ** 3 == (1 + w) * (1 - (1 - f) ** 3)
