"""Reserve all six charged spectra. Predict a line from one neutral clock."""

from math import atan2, cos, hypot

import numpy as np

from ....timing.reader import overlap, ratio
from ...settling.individual.experiment import TICK
from ...settling.individual.reader import POWER as FIELD_POWER
from ...settling.individual.triangle import calibrated, emission, infer, material, sides
from ...settling.movement.preparation import check_domain
from ...settling.neighbours import product
from ...settling.phase import Train, counts, fit, predicted
from ..apparatus import envelopes
from ..law import MATCHED
from ..motion import leakage
from ..reader import POWER
from .hands import block, calibrate, instrument


DEPTH = 12
ERROR = .07
TILT = .10


def release(phase, left, right, tick, homes):
    """Fixed launch at each end. The prepared pair is the other arm."""
    delays = 2.**np.arange(DEPTH+1)
    values = np.exp(1j*phase*delays)
    main = phase
    weight = 1.
    for z, u in (left, right):
        angle = atan2(u, z)/2
        w = cos(angle-TILT)**2
        length = hypot(z, u)
        lo, hi = tick*(z-length), tick*(z+length)
        main -= lo
        weight *= w
        values *= w*np.exp(-1j*lo*delays)+(1-w)*np.exp(-1j*hi*delays)
    remainder = 2*(1-weight)+2*leakage(homes, 1 << DEPTH)+1e-8
    if not 0 < tick <= .0125 or remainder+.02 > ERROR:
        raise ValueError("The launch does not resolve one spectral line")
    train = Train(tuple(values.real.tolist()), tuple(values.imag.tolist()))
    return train, float(main), remainder


def read(train):
    """The charged detector supplies only signed records."""
    if len(train.sine) != DEPTH+1:
        raise ValueError("Incomplete charged spectrum")
    return fit(train, ERROR)


def forecast(phases):
    """Only neutral clocks enter. Compare two alternatives to the stationary line."""
    d = phases["base"]
    omega = product(d, calibrate(phases).stretch)
    correction = (d-phases["mate"]+phases["lower"]-phases["upper"]).scale(.25)
    return {"precession": omega, "diagonal": d+correction, "line": omega+correction}


def analyse(paths, hidden, expected):
    result = infer(paths)
    if hidden.links[::2] != result["homes"][::2] or hidden.mutual is None:
        raise ValueError("Wrong reserve comparison")
    held = material(hidden)
    overlap(held, result["withheld_forecast"])
    observed = result["sums"][0]
    overlap(observed, expected["line"])
    return dict(result, withheld=held, per_hand_radian=ratio(observed, expected["precession"]),
                above_diagonal=observed.low-expected["diagonal"].high,
                above_precession=observed.low-expected["precession"].high)


def comparison(net, final, repair, *, tick=TICK, square=0., verbose=False):
    """Calculate ideal detector fits and the envelope of all in-tolerance reports."""
    check_domain(net, final, repair)
    if not (0 < tick <= TICK and abs(square) <= .01 and repair.branch in ("electric", "global")):
        raise ValueError("Outside the charged comparison")
    triangle = sides(net)
    x = triangle[0][0]
    readings = instrument(net, final, repair, x, 8, tick)
    expected = forecast(envelopes(readings))
    fitted, possible, records = {}, {}, []
    worst = 0.
    for i, path in enumerate(triangle):
        j = (i+1) % 3
        for a, b, route in ((i, j, path), (j, i, path[::-1])):
            left, _, right = route
            if left in net.neighbours[right]:
                raise ValueError("The two released spins may interact")
            sizes, phase, settings = emission(net, final, repair, route, tick, field_kernel=MATCHED)
            spins = [block(net, final, repair, y, 6) for y in (left, right)]
            # Optional change at every home. The two excess charges are -3 and +3.
            train, line, remainder = release(phase+18*tick*square, *spins, tick, len(final))
            worst = max(worst, remainder)
            fit_band = read(train)
            cover = predicted(line, ERROR, power=DEPTH)
            if not cover.low <= fit_band.low <= line <= fit_band.high <= cover.high:
                raise ArithmeticError("The blind fit lost the stationary line")
            fitted[a, b] = calibrated(route, sizes, fit_band, settings)
            possible[a, b] = calibrated(route, sizes, cover, settings)
            if verbose:
                records.append({"links": route, "lengths": sizes, "controls": settings,
                                "signs": train, "fit": fit_band})
    held = fitted.pop((0, 2))
    reserve = possible.pop((0, 2))
    means = 2*(len(readings)*(POWER+1)+6*(DEPTH+1+6*(FIELD_POWER+1)))
    result = {"neutral": expected, "fits": analyse(fitted, held, expected),
              "envelope": analyse(possible, reserve, expected),
              "remainder": worst, "signed_means": means, "per_mean": counts(means)}
    if verbose:
        result.update(neutral_settings=readings, records=records)
    return result
