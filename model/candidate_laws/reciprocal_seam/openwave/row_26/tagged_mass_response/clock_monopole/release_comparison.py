"""Compare optical clock transfer and held freely falling clock records in the dust fixture."""
from fractions import Fraction as F
from math import ceil, floor


def display(interval):
    scale = 10**10
    return [floor(interval[0]*scale)/scale, ceil(interval[1]*scale)/scale]


def release_radius(mu, radius, time):
    """Enclose the endpoint before the first crossing of radius/2."""
    lo, hi = mu
    if not (0 < lo <= hi and 4*hi*time[1]**2 < radius**3):
        raise ValueError("Positive mass and the short release window are required")
    minimum = radius-2*hi*time[1]**2/radius**2
    return (radius-hi*time[1]**2/(2*minimum**2),
            radius-lo*time[0]**2/(2*radius**2))


def release_mass(radius, time, endpoint):
    rlo, rhi = endpoint
    if not (0 < rlo <= rhi < radius and time[0] > 0):
        raise ValueError("The release must resolve an inward displacement")
    return (2*(radius-rhi)*rlo**2/time[1]**2,
            2*(radius-rlo)*radius**2/time[0]**2)


def optical_mass(record, radius, far, tick):
    # Allow two full clock ticks plus 2e-8 proper units per spacing.
    # This exceeds rounding and both outward flight error bounds for the
    # static, time-translation invariant transfer at stationary rate <= 1.
    tol = 2*tick+F(2, 10**8)
    if F(record['outgoing_error']) > F(1, 10**8):
        raise ValueError("Outside the chosen forward-flight error allowance")
    emission = (record['emitted'][1]-record['emitted'][0])*tick
    reception = (record['received'][1]-record['received'][0])*tick
    low, high = (emission-tol)/(reception+tol), (emission+tol)/(reception-tol)
    if not (0 < low < high < 1 and 0 < radius < far):
        raise ValueError("Unresolved stationary clock ratio")

    def invert(q):
        return (1-q*q)/(2/radius-2*q*q/far)
    return invert(high), invert(low)


def check(tape, clock_masses):
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    radius, far = map(F, tape['radii'])
    tick = F(2)**tape['tick_exponent']
    output = {}
    for name, records in tape['arms'].items():
        timing = optical_mass(records, radius, far, tick)
        changed = name == 'light_alone_collar_blind'
        mu = tuple(F(str(x)) for x in clock_masses['ordinary' if changed else name])
        assert max(timing[0], mu[0]) < min(timing[1], mu[1])
        meetings = {}
        for probe, series in records['releases'].items():
            readings = {}
            for label, row in series.items():
                duration = row['clock_ticks']*tick
                assert duration == F(label)
                time = duration-tick, duration+tick
                r = row['radius_ticks']*tick
                err = F(1, 10**10) + tick
                assert F(row['error']) <= F(1, 10**10)
                endpoints = r-err, r+err
                forecast = release_radius(mu, radius, time)
                falling = release_mass(radius, time, endpoints)
                if changed:
                    assert endpoints[1] < forecast[0] and timing[1] < falling[0]
                else:
                    assert forecast[0] <= endpoints[0] and endpoints[1] <= forecast[1]
                    assert max(timing[0], falling[0]) <= min(timing[1], falling[1])
                readings[label] = dict(forecast_radius=display(forecast),
                                       measured_radius=display(endpoints),
                                       mass_from_release=display(falling))
            meetings[probe] = readings
        assert set(meetings) == {'1', '3'} and meetings['1'] == meetings['3']
        output[name] = dict(mass_from_clock_transfer=display(timing),
                            incompatible_with_common_mass=changed, releases=meetings)
    assert set(output) == {'ordinary','held','light_alone_collar_blind'}
    return output
