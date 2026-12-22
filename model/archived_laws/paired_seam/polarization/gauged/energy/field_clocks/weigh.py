"""Reserve every charged work reading. Calibrate with the neutral spin pair."""

import numpy as np

from ...timing.reader import overlap, ratio
from ..settling.individual.experiment import TICK, report as signed_work
from ..settling.individual.triangle import sides
from ..settling.phase import counts, predicted
from ..settling.words import FULL, STRENGTH
from .apparatus import hands
from .law import MATCHED
from .reader import POWER


def neutral(net, final, repair, face):
    """X comparisons from the clock, then the same spin pair in the Z basis."""
    x = sides(net)[0][0]
    if x not in face:
        raise ValueError("A must be in the clock comparison")
    zero = np.zeros(len(final))
    phases = hands(net, final, repair, face, zero, (TICK,)*len(face), settled=True)
    data = {name: phases[x, 8, name, -1, -1] for name in ("base", "mate", "stars")}
    # In the transverse basis the on-site spin diagonals have opposite signs.
    # Orient the second label so that a positive reading raises either spin.
    r = abs(final[0].counter)
    u, v = np.sqrt(net.on_site[x])
    rest = -2*r*(FULL-STRENGTH[8])
    for name, partner in (("lower", -v), ("upper", v)):
        data[name] = float(TICK*2*u*(1-repair.coupling*(rest+partner)))
    return x, data


def forecast(phases):
    """Only five neutral phase intervals enter. All outputs refer to A's tick."""
    if set(phases) != {"base", "mate", "stars", "lower", "upper"}:
        raise ValueError("Incomplete neutral calibration")
    ordinary = phases["base"]
    same = ordinary-phases["mate"]
    across = ordinary-phases["stars"]
    transverse = phases["lower"]-phases["upper"]
    hand = ordinary+same.scale(1.5)-across.scale(.5)
    total = ordinary+(same+transverse).scale(.25)
    removal = hand.scale(.5)-same.scale(.25)
    return {"clock": hand, "pair": total, "remove": removal, "add": total-removal,
            "pair_per_clock_radian": ratio(total, hand)}


def comparison(net, final, repair, face, *, verbose=False):
    a, phases = neutral(net, final, repair, face)
    estimate = forecast({k: predicted(v, power=POWER) for k, v in phases.items()})
    charged = signed_work(net, final, repair, verbose=verbose, field_kernel=MATCHED)
    if a != charged["reader"]:
        raise ArithmeticError("The charged comparison changed homes")
    overlap(estimate["pair"], charged["preserving_charge"]["sums"][0])
    for name, j in (("remove", 6), ("add", 16)):
        overlap(estimate[name], charged["single_costs"][j])
    means = 2*len(phases)*(POWER+1)
    return {"home": a, "neutral_phases": phases, "neutral_forecast": estimate,
            "neutral_means": means, "shots_per_mean": counts(means), "charged": charged}
