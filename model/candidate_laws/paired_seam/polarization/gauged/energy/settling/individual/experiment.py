"""Calculate signed records on a charged reference and test a quadratic response."""

import numpy as np

from ......reader import Band
from ....law import charges
from ..movement.preparation import check_domain, field, ledger, pentagon
from ..neutral import work
from ..phase import SHORT_RADIUS, allowance, counts, fit, predicted, send
from ..routes import geometry
from ..words import STRENGTH
from .design import SIGNED, design
from .reader import POWER, bookings, read, solve
from .triangle import comparison


TICK = .0125


def shares(net, repair):
    """Use actual exterior link words on both preparations."""
    (path, _), _ = geometry(net)
    ring = pentagon(net)
    p = charges(repair.branch)[3]
    prices = {(0, 0): 0.}
    for ref in (-3, 3):
        for turn in (0, 1):
            flux = ledger(net, path, ring, -ref*p//3, turn*p, False)
            _, gf = field(net, flux)
            prices[ref, turn] = gf[path[0]]
    return prices


def emission(net, final, repair, *, linear=0., square=0.):
    """Optional changed laws add local multiples of integer Q and its square."""
    r = check_domain(net, final, repair)
    (path, _), _ = geometry(net)
    m = np.array(STRENGTH)*r
    h = repair.coupling
    profile = shares(net, repair)
    d = design()
    indices = bookings()
    choices = [j for j, _ in indices]
    prices = np.array([profile[int(d.before[j] @ SIGNED), k] for j, k in indices])

    def cost(words):
        lost, added = np.split(words[choices], 2, axis=1)
        q = words[choices] @ SIGNED
        material = work(net, path[0], m, h, lost, added)
        return material-h*prices*((lost+added) @ m)+linear*q+square*q*q

    values = TICK*(cost(d.after)-cost(d.before))
    return dict(zip(indices, map(float, values), strict=True))


def direct_envelope(phases, homes):
    """Any fit of unfiltered data in the certified noise range, in ticks of A."""
    subdivisions = 2500*homes
    error = 2*subdivisions*allowance(.008, SHORT_RADIUS)+1e-11
    return solve({k: Band(v-error, v+error) for k, v in phases.items()})


def report(net, final, repair, *, verbose=False, field_kernel=None):
    a, _, b = geometry(net)[0][0]
    phases = emission(net, final, repair)
    angular = solve({k: predicted(v, power=POWER) for k, v in phases.items()})
    direct = direct_envelope(phases, len(final))
    trains = {k: send(v, power=POWER) for k, v in phases.items()}
    fitted = read(trains)
    singles = np.eye(20, dtype=int)
    # None of these isolated changes are inputs. Further checks use physical
    # zero-flux words with eight to twenty changed bits.
    hold = np.concatenate((np.eye(10, dtype=int), np.eye(10, dtype=int)), axis=1)
    hold = np.array([np.roll(hold, i, axis=0)[:m].sum(axis=0)
                     for i in range(10) for m in (4, 6, 8, 10)])
    hidden = np.unique(hold, axis=0)
    words = np.vstack((singles, hidden))
    m = np.array(STRENGTH)*abs(final[0].counter)
    truth = TICK*work(net, a, m, repair.coupling, *np.split(words, 2, axis=1))
    for scale in (angular, direct, fitted):
        if any(not b.low <= v <= b.high for b, v in zip(scale.predict(words), truth, strict=True)):
            raise ArithmeticError("The material cost is outside the forecast")
    for bound, v in zip(angular.predict(hidden), truth[20:], strict=True):
        trial = fit(send(float(v)/4, power=POWER)).scale(4)
        if max(bound.low, trial.low) > min(bound.high, trial.high):
            raise ArithmeticError("The omitted many-mode reading excludes the forecast")
    conserved = comparison(net, final, repair, TICK, verbose=verbose, field_kernel=field_kernel)
    if not conserved["sums"][0].low <= truth[6]+truth[16] <= conserved["sums"][0].high:
        raise ArithmeticError("The independently measured sum disagrees")
    d = design()
    wraps = np.flatnonzero((d.after-d.before) @ SIGNED)
    count = 2*(POWER+1)*(len(phases)+len(hidden)+6*(5 if field_kernel is None else 7))
    out = {"reader": a, "compensator": b, "tick": TICK, "settings": len(phases),
           "rank": len(d.numerator), "integer_changes": wraps.tolist(),
           "signed_means": count, "shots_per_mean": counts(count),
           "held_out_neutral": len(hidden), "single_costs": angular.predict(singles),
           "preserving_charge": conserved,
           "subdivisions": 2500*len(final),
           "unfiltered_means": 10*len(phases),
           "unfiltered_shots_per_mean": counts(10*len(phases), error=SHORT_RADIUS),
           "unfiltered_single_costs": direct.predict(singles)}
    if verbose:
        out["phases"] = [{"setting": key, "phase": value} for key, value in phases.items()]
        out["reference"] = d.before.tolist()
        out["changes"] = d.after.tolist()
        out["withheld"] = [{"word": w.tolist(), "phase": float(v), "interval": band}
                           for w, v, band in zip(hidden, truth[20:], angular.predict(hidden),
                                                 strict=True)]
    return out
