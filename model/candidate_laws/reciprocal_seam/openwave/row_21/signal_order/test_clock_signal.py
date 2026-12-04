import json
from math import cos, pi, sin, sqrt
from cmath import exp

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_21.signal_order import clock_signal as clock


def test_unknown_clock_and_reference_transmit_on_the_registered_mouths():
    (source, _), (destination, _) = clock.geometry()
    outward, mapped = clock.transport(source, destination)
    # Native pi pulses are literal swaps on every column. Include a reference
    # with zero exposure to detect a spurious global phase on the transported chip.
    initial = np.eye(24, dtype=complex)[:, [*source, 23]]
    for edges, duration in outward:
        assert len({site for edge in edges for site in edge}) == 2*len(edges)
        assert duration == pi
        initial = clock.evolve(initial, edges, duration)
    np.testing.assert_allclose(initial, np.eye(24)[:, [*mapped, 23]], atol=2e-13, rtol=0)
    assert sum((source[0], destination[0]) in edges for edges, _ in outward) == 3


def test_independent_spectral_clock_and_echo_intervals():
    stored = json.loads(clock.OUT.read_bytes())
    assert clock.matches(clock.OUT, clock.result())
    assert stored["registered_marginals"] <= clock.BANK_LIMIT
    j = stored["journey"]
    # At full swaps a one-stock pulse transfers phase +1. Two complete
    # itineraries cost ten pi exposures, while only the stop runs the chip.
    expected = {"at_departure": 0, "at_far_arrival": 0, "at_far_reply": pi/3, "at_reunion": pi/3,
                "parked_duty_control": pi/3, "stayed_at_home": 10*pi+pi/3,
                "outward_clock": 5*pi, "inward_clock": 5*pi, "turn_clock": pi/3}
    for name, duration in expected.items():
        low, high = j[name]["elapsed_micro"]
        assert low <= duration*1e6 <= high
        for gap, counts in zip((1.5, (sqrt(297)-17)/4), j[name]["triangle_and_path_XY_clicks"], strict=True):
            rates = (1+np.array([cos(gap*duration), sin(gap*duration)]))/2
            assert max(abs(np.asarray(counts)/clock.SHOTS - rates)) < clock.RADIUS
    for arm in stored["echoes"]:
        assert arm["sender_and_capture_store_clicks"] == {
            "return": [clock.SHOTS, 0], "capture": [0, clock.SHOTS], "vacant": [0, 0]}
        low, high = arm["half_round_trip_less_delay_micro"]
        assert low <= pi*1e6 <= high
    low, high = stored["uniform_radar_leg_reunion_micro"]
    assert low <= (pi/3+2*pi*sqrt(24))*1e6 <= high
    assert high < j["stayed_at_home"]["elapsed_micro"][0]
    assert low > j["at_reunion"]["elapsed_micro"][1]


def test_zero_or_incompatible_visibility_cannot_date_a_clock():
    gap = 1.5
    half = clock.SHOTS//2
    for clicks in ([half, half], [3*half//2, half], [clock.SHOTS, clock.SHOTS]):
        with pytest.raises(ValueError, match="unit-visibility"):
            clock.candidates(clicks, gap)
    # The confidence disk for this shortened hand reaches the unit circle.
    # Its actual X and Y confidence intervals jointly exclude every unit phase.
    x = 1 - 2.4*clock.RADIUS
    with pytest.raises(ValueError, match="unit-visibility"):
        clock.candidates([round((1+x)*half), half], gap)
    # An off-circle sample can still be compatible with the true hand. Check
    # the angular enclosure on both sides of each axis and on the read-domain ends.
    for elapsed in (0., .001, 1., 2., 3., 4., 15., clock.LIMIT):
        direction = np.array([cos(gap*elapsed), sin(gap*elapsed)])
        for perturbation in ((.9, .9), (-.9, .9), (.9, -.9), (-.9, -.9)):
            probabilities = np.clip((1+direction)/2 + clock.RADIUS*np.array(perturbation), 0, 1)
            clicks = np.rint(clock.SHOTS*probabilities).astype(int)
            assert any(a <= elapsed <= b for a, b in clock.candidates(clicks, gap))


def test_joint_two_stock_clock_reading_is_a_common_reunion_event():
    joint = json.loads(clock.OUT.read_bytes())["joint_reunion"]
    assert joint["two_stock_dimension"] == 276
    for key, duration in (("transported_elapsed_micro", pi/3), ("stationary_elapsed_micro", 10*pi+pi/3)):
        lo, hi = joint[key]
        assert lo <= duration*1e6 <= hi
    for panel, gap in zip(joint["panels"], (1.5, (sqrt(297)-17)/4), strict=True):
        for column, phase in (("X_both_bright_dark_order", cos), ("Y_both_bright_dark_order", sin)):
            u, v = [(1+phase(gap*t))/2 for t in (pi/3, 10*pi+pi/3)]
            law = np.outer([u, 1-u], [v, 1-v]).ravel()
            counts = np.asarray(panel[column])
            assert counts.sum() == clock.SHOTS
            assert max(abs(counts/clock.SHOTS-law)) < clock.RADIUS+.5/clock.GRID
    assert joint["panels"][0]["Y_both_bright_dark_order"] == [0, clock.SHOTS, 0, 0]


def test_first_arrival_from_independent_two_parity_blocks():
    def endpoint(d, t):
        a = 8.5
        omega = sqrt((d-a)**2/4+.25)
        return exp(-1j*(a+d)*t/2)*(cos(omega*t)-1j*(a-d)*sin(omega*t)/(2*omega))

    record = json.loads(clock.OUT.read_bytes())
    for row in record["passive_early_arrivals"]:
        n, d = row["exposure_in_pi"]
        t = pi*n/d
        p = abs((endpoint(16.5, t)-endpoint(17.5, t))/2)**2
        for (lo, hi), (active, closed) in zip(row["simultaneous_probability_bounds_nano"],
                                              row["forward_reverse_full_and_gated"], strict=True):
            assert lo <= p*1e9 <= hi and closed == 0
            if t:
                assert active > 0 and lo > 0
