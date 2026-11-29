import math

import numpy as np
import pytest

from .clock_bridge import run


@pytest.fixture(scope="module")
def bridge():
    return run()


def test_n4_phase_follows_published_interval_echo_ticks(bridge):
    shots = bridge["shots_per_setting"]
    radius = math.sqrt(math.log(2 * 12 / 0.01) / (2 * shots))
    step = bridge["n4_phase_per_accepted_tick"]
    for specimen in bridge["specimens"]:
        traveller, home = (specimen["public_reunion"][owner] for owner in ("traveller", "home"))
        primary = sum(specimen["traveller_primary_bits"])
        assert traveller < primary
        frequencies = []
        for count, key in ((traveller, "traveller_reads"), (home, "home_reads"),
                           (primary, "traveller_all_primaries_control")):
            bank = specimen[key]
            reading = np.array([bank[setting]["yes"] / shots for setting in ("in_phase", "quadrature")])
            expected = (1 + np.array([np.cos(step * count), np.sin(step * count)])) / 2
            assert np.max(abs(reading - expected)) < radius
            frequencies.append(reading)
        assert np.max(abs(frequencies[0] - frequencies[2])) > 0.1


def test_full_seam_is_singular_and_the_clock_has_an_integer_alias(bridge):
    assert bridge["one_step_linear_rank"] == 18 < bridge["dimension_of_matrix_algebra"]
    half_tick = bridge["half_tick_return"]
    assert half_tick["declared_generator"] > 0.98
    assert half_tick["integer_alias"] < 0.02
    assert sum(half_tick.values()) == pytest.approx(1, abs=1e-12)
