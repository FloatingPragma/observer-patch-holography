"""Optional independent fixed-address optical and clock audit (Python 3 with SciPy).

Run alongside the OW-27 data directory or pass the path to dust-clocks.json.
The angle-to-apsis shooting method holds the beacon locations fixed while
solving for the impact parameter. It reads only the two-beacon record.
"""

import argparse
import json
from math import asin, pi, sqrt
from pathlib import Path

from scipy.integrate import solve_ivp
from scipy.optimize import brentq


MASS_LENGTH = 19 / 132
OUTER_RADIUS = 12
ANGLE = 2 * pi / 3


def exterior_reading(mass):
    lapse = sqrt(1 - 2 * mass / OUTER_RADIUS)

    def at_half_angle(impact):
        def derivative(angle, state):
            u, v, _ = state
            return v, 3 * mass * u**2 - u, 1 / (impact * u**2 * (1 - 2 * mass * u))

        start = 1 / OUTER_RADIUS, sqrt(1 / impact**2 - (lapse / OUTER_RADIUS)**2), 0
        path = solve_ivp(derivative, (0, ANGLE / 2), start, method="DOP853", rtol=2.4e-14, atol=1e-15)
        if not path.success:
            raise ValueError(path.message)
        return path.y[:, -1]

    # At the midpoint of a symmetric ray between these two beacons, du/dφ = 0.
    impact = brentq(lambda b: at_half_angle(b)[1], 0.3 * OUTER_RADIUS, 0.82 * OUTER_RADIUS, xtol=1e-14)
    _, _, quarter_trip = at_half_angle(impact)
    bend = ANGLE + 2 * asin(impact * lapse / OUTER_RADIUS) - pi
    return bend, 4 * quarter_trip * lapse


def period(record):
    emitted = record['emitted_bins'][1] - record['emitted_bins'][0]
    received = record['received_bins'][1] - record['received_bins'][0]
    if not (emitted > 0 and received > 0):
        raise ValueError('Nonpositive local period')
    return emitted / received


def check(data):
    if abs(data['beacon_separation_radians'] - ANGLE) > 1e-12 or data['clock_bin'] != 2**-20:
        raise ValueError('Wrong apparatus scale or angular separation')
    blank_bend, blank_trip = exterior_reading(0)
    bend, held_trip = exterior_reading(MASS_LENGTH)
    if abs(blank_bend) > 1e-12:
        raise ValueError('The blank ray has a resolved deflection')
    read = data['readings']
    def legs(arm):
        equal = read[arm]['equal']
        result = 0
        for direction in ('forward', 'reverse'):
            shot = equal[direction]
            if shot['radii'] != [OUTER_RADIUS, OUTER_RADIUS] or abs(period(shot) - 1) > 2 * data['clock_bin']:
                raise ValueError('Wrong equal-radius beacons or unresolved clocks')
            result += shot['received_bins'][0] - shot['emitted_bins'][0]
        return result * data['clock_bin']

    observed_bend = sum(read['held']['equal'][d]['receiver_bearing_radians'] for d in ('forward', 'reverse')) + ANGLE - pi
    observed_delay = legs('held') - legs('blank')
    predicted_delay = held_trip - blank_trip
    if abs(observed_bend - bend) > 2e-9 or abs(observed_delay - predicted_delay) > 4 * data['clock_bin']:
        raise ValueError('Fixed-endpoint ray disagrees with the measured bearings or proper-time bins')
    ratio = sqrt((1 - 2 * MASS_LENGTH / 8) / (1 - 2 * MASS_LENGTH / 12))
    for direction, radii, predicted in [('forward', [8, 12], ratio), ('reverse', [12, 8], 1 / ratio)]:
        record = read['held']['unequal'][direction]
        low, high = record['frequency_ratio_interval']
        if record['radii'] != radii or not (low <= predicted <= high and low <= period(record) <= high):
            raise ValueError('Unequal-radius frequency transfer failed')
    return dict(predicted_bend_rad=bend, observed_bend_rad=observed_bend,
                predicted_excess_time=predicted_delay, observed_excess_time=observed_delay,
                time_residual_in_clock_bins=(observed_delay - predicted_delay) / data['clock_bin'],
                predicted_inner_to_outer_frequency=ratio, predicted_outer_to_inner_frequency=1 / ratio)


if __name__ == '__main__':
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument('receipt', nargs='?', type=Path, default=Path(__file__).resolve().parent / 'data/dust-clocks.json')
    print(json.dumps(check(json.loads(cli.parse_args().receipt.read_text())), indent=2))
