"""Check return identifications and recoil with the same set of active observers."""

import json
from math import sqrt

import numpy as np

from ..blank import spectrum
from ..impulse import electric, ruler
from ..joined import sector
from ..joint_price import bath
from ..mobile import purchases
from ..return_field import comparison, reference
from . import echo, guide, signal


def recoil(g, credit):
    """Necessary durations in a common optical chart with stationary endpoints."""
    upper = 3*g*credit
    return dict(credit=credit, product=upper, moving_product=4*upper,
                radial_duration=sqrt(1/upper), trace_duration=sqrt(3/upper))


def experiment():
    chart, d, curl, graph, parks = purchases.survey()
    live = graph.copy()
    live.remove_nodes_from(parks)
    signs = sector.prepare(live)
    data = sector.links(chart, live)
    env, _, _, _ = reference.compare(chart, d, curl, graph, live, parks)
    i, j = data.edges.T
    jump = max(int(max(max(hi[i]-lo[j]), max(hi[j]-lo[i]))) for lo, hi in env.values())
    if (jump/reference.TICKS >= signal.JUMP or
            any(min(lo) <= 0 or max(hi)/reference.TICKS >= signal.STATIC
                for lo, hi in env.values())):
        raise ValueError("Check controller and static price envelope")
    theta, full = spectrum.axes(chart)
    alpha = full[data.index]
    del full
    results = signal.all_links(data, len(live), alpha)
    paid = comparison.estimates(live, data, theta, alpha, env)
    for divisor, credit, result in zip((1, 2), (comparison.HIGH, comparison.LOW), results,
                                       strict=True):
        # Same incoming trial at half rate. Include the angular allowance in hopping.
        upper = max(row["upper"] for row in paid["rows"].values())
        upper -= (1-1/divisor)*(paid["hopping"]+comparison.ANGLE)
        if not (upper < credit and result["rate"] == bath.G/divisor):
            raise ValueError("Recheck nonempty purchase band at this rate")
        result["trial_ceiling"] = upper
        result.update(recoil(result["rate"], credit))
    pulse = ruler.recover(live)
    points, _, _ = electric.register(pulse, data, sorted(live))
    returns = echo.compare(live, data, chart, pulse, points)
    return dict(manifest_sha256=bath.source.waves.step.PIN, parks=parks, active=len(live),
                cycles=signs["cycles"], modes=len(theta), jump=jump/reference.TICKS,
                channels=results, echoes=returns, guide=guide.compare(live))


if __name__ == "__main__":
    print(json.dumps(experiment(), indent=2, allow_nan=False))
