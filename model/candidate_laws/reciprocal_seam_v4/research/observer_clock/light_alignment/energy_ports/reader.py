"""Make signed decisions from flags, work bins and the detector's own clock."""

from math import asin, log, sqrt

from . import limits


def line(transfers, attempts, risk):
    """Single stationary line on the first increasing lobe. No spectral floor input."""
    if not (0 <= transfers <= attempts and attempts > 0 and 0 < risk < 1):
        raise ValueError("Check count and risk")
    p = transfers/attempts
    width = sqrt(log(2/risk)/(2*attempts))
    a, b = max(0., p-width), min(1., p+width)

    def fourth(u):
        return 4*u*(1-u)

    upper = 1. if a <= .5 <= b else max(fourth(a), fourth(b))
    return dict(mean=[(asin(sqrt(u))/2)**2 for u in (a, b)],
                four=[min(fourth(a), fourth(b)), upper])


def infer(transfers, attempts, half=False, risk=.005):
    """Cover the mean of a whole paid band. Empty intersections reject the calibration."""
    if not (0 <= transfers <= attempts and attempts > 0 and 0 < risk < 1):
        raise ValueError("Check count and risk")
    meter = limits.meter(half)
    p = transfers/attempts
    width = sqrt(log(2/risk)/(2*attempts))
    a = max(float(meter["two_low"]), p-width)
    b = min(float(meter["two_high"]), p+width)
    if a > b:
        raise ValueError("Two-count rate outside calibration")

    def inverse(u):
        return (asin(sqrt(u))/2)**2

    prediction = 4*b*(1-b)-float(meter["four_shortfall"]), 4*a*(1-a)
    return dict(mean=(inverse(a), inverse(b)+float(meter["inversion_bias"])),
                four=prediction)


def score(start, stop, half=False):
    """Use a uniform random sign and axis. Every failure after purchase scores zero."""
    _, low, high = limits.setting(half)
    q2 = float(limits.Q**2)
    if not float(low) <= start <= float(high):
        raise ValueError("Check purchase receipt")
    if stop is None:
        return 0.
    if not float(low-limits.BIN) <= stop <= limits.CAP:
        raise ValueError("Check terminal bin")
    floor = float(low)
    free = floor/(sqrt(floor*floor+q2)+floor)-float(high*limits.BIN)/q2
    return min(.5, start*(stop-start)/q2)-free
