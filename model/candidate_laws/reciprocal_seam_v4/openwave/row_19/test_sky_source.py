"""Check individual tap support, shell integration and the unused radial comparison."""

import json
from math import pi, sqrt

import numpy as np
import pytest
from scipy.integrate import quad

from . import sky_source as s


def test_spherical_mean_and_two_node_rule():
    for w in (s.U, s.V):
        for radius in (0, 1 / 4, 1 / 2):
            nodes = s.draws(w, radius)
            assert min(y for _, y in nodes) > 0
            assert sum(y for _, y in nodes) == 1
            integral = quad(
                lambda z: 0.5 / sqrt(radius**2 + w**2 - 2 * w * radius * z), -1, 1
            )[0]
            assert sum(y / d for d, y in nodes) == pytest.approx(integral, abs=1e-11)
            assert integral == pytest.approx(1 / max(w, radius), abs=1e-11)


def test_full_menu_against_compact_difference():
    stored = json.loads(s.OUT.read_text())
    assert stored["N"] == s.N and stored["width"] == s.WIDTH
    for shift, old in zip((0, 1 / 160), stored["runs"], strict=True):
        fresh = s.run(shift)
        assert old["shift"] == shift
        k, g = s.signs.shape(s.WIDTH, s.N, shift)
        stops = np.arange(k[0] - 1, k[-1] + 2)
        assert old["stops"] == [stops[0], stops[-1]]
        h = np.convolve(g, [1, 0, -1]) * s.N / 2
        energy = pi * (s.signs.ORIGIN + stops / s.N) @ (h**2) / s.N
        for reading in (fresh, old):
            assert abs(reading["energy_per_copy"] - energy) < 1e-7
            for shot in reading["shots"]:
                assert 0 <= shot["first"] < stops[0]
                assert stops[-1] < shot["last"] <= s.signs.guide.HORIZON
                assert shot["blank"] > 0.87
                assert abs(shot["marked"]["power"] * shot["distance"] - energy) < 1e-7
            a, b = (reading["profiles"][key] for key in ("A", "B"))
            for group, count in ((a, 2), (b, 1)):
                assert list(group["radii"]).count(0) == count
                assert abs(group["inferred_inner"] - count * energy) < 1e-7
                assert abs(group["readings"][0]["power"] - 20 * energy) < 1e-7
            gap = [
                pb["agreement"] - pa["agreement"]
                for pa, pb in zip(a["readings"], b["readings"], strict=True)
            ]
            assert abs(gap[0]) < 1e-13 and gap[1] > 3.8e-6
        for key in ("A", "B"):
            for x, y in zip(
                fresh["profiles"][key]["readings"],
                old["profiles"][key]["readings"],
                strict=True,
            ):
                assert abs(x["agreement"] - y["agreement"]) < 1e-13
    assert stored["runs"][1]["energy_per_copy"] / stored["runs"][0][
        "energy_per_copy"
    ] == pytest.approx(81 / 80, abs=1e-8)
