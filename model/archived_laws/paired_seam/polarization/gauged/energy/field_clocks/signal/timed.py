"""Reserve all field signs. The two clocks read the length of the release."""

from ......reader import Band
from ....law import prices
from ....timing.reader import overlap, ratio
from ...settling.movement.preparation import check_domain
from ...settling.phase import counts
from ...settling.words import FULL
from ..apparatus import envelopes
from ..motion import leakage
from ..reader import POWER
from .calibration import centre, emission, infer, radius
from .evolution import evolve, launch, signs
from .experiment import ERROR as SIGN_ERROR, NUMERICAL, decode
from .hands import (
    ERROR, MAX_DURATION, calibrate, choices, elapsed, instrument, readings, separation, witnesses,
)
from .operator import generator, layout


def intervals(values, width):
    return [Band(max(-1., v-width), min(1., v+width)) for v in values.ravel().tolist()]


def predict(patch, end, clock, duration, check_error):
    """No service count, tick duration, bare generator or observed field sign."""
    ticks = ratio(duration, clock.price[1])
    h = clock.operator(patch)
    norm = float(abs(h).sum(axis=1).max())
    error = ticks.high*clock.error(patch)+radius(ticks)*norm
    y = evolve(h, centre(ticks), launch(end))
    predicted = intervals(signs(y, end), 2*(NUMERICAL+check_error+error))
    return {"equivalent_ticks": ticks, "forecast": predicted, "decision": decode(predicted)}


def comparison(net, final, repair, *, end=0, exposure=1.87, verbose=False):
    """The emitter sets an exposure within a known window. It stays out of both readers."""
    r = check_domain(net, final, repair)
    patch = layout(net)
    scale = 1+2*repair.coupling*r*FULL
    unit = scale*prices()[1]
    if not 0 < exposure*unit <= MAX_DURATION:
        raise ValueError("Outside the exposure window")
    names = witnesses(net, patch)
    specs = []
    aliases = []
    # The emitter promises exposure <= 5 in generator units on every trial.
    worst = leakage(len(final), 400)
    width = 2*(ERROR+2*worst)+1e-10
    for (x, i), gear in zip(names, (.011, .0095), strict=True):
        records = instrument(net, final, repair, x, i, gear)
        hand = calibrate(envelopes(records))
        pair = readings(net, final, repair, x, i, exposure)
        allowed = choices(hand, pair, width)
        aliases.append(allowed)
        specs.append({"home": x, "slot": i, "hand": hand, "signs": pair, "turns": len(allowed)})
        if verbose:
            specs[-1].update(records=records, intervals=allowed)
    duration = elapsed(*aliases)
    bound = separation(specs[0]["hand"], specs[1]["hand"], width)
    if duration.high-duration.low > bound["duration_width"]+1e-12:
        raise ArithmeticError("Incompatible clock resolution")
    settings = emission(net, final, repair, patch, end, .0107)
    clock = infer(envelopes(settings), len(patch.rings[end]))
    result = predict(patch, end, clock, duration, worst)

    # Open the hidden exposure and the field calculation only after prediction.
    value = unit*exposure
    if not duration.low <= value <= duration.high:
        raise ArithmeticError("The hand interval excludes the release")
    h = generator(patch, prices()*scale, scale, repair.coupling/scale**2)
    y = evolve(h, exposure, launch(end))
    late = intervals(signs(y, end), 2*(NUMERICAL+worst+SIGN_ERROR))
    for a, b in zip(result["forecast"], late, strict=True):
        overlap(a, b)
    means = (12+len(settings))*2*(POWER+1)
    result.update(witnesses=specs, receiver=patch.book(end), sender=patch.book(2-end),
                  duration=duration, bound=bound, held=late, phase_means=means,
                  per_mean=counts(means, risk=.004), per_hand=counts(4, ERROR, .003),
                  per_sign=counts(4, SIGN_ERROR, .003))
    if verbose:
        result.update(gear_calibration=list(settings.items()), emitter_exposure=exposure)
    return result
