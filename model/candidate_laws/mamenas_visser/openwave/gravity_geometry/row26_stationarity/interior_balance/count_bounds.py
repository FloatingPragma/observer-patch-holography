"""A conservative finite Bernoulli interval, including very large grouped banks."""

import math


def interval(hits, n, risk):
    """Invert Bernstein using v=p(1-p) <= min(x,1-x)+abs(p-x).

    With l=log(2/risk)/n, Bernstein gives d<=sqrt(2*l*v)+2*l/3
    for d=abs(x-p). Solving the quadratic after inserting v<=min(x,1-x)+d
    bounds d by sqrt(2*l*min(x,1-x))+4*l. Endpoints are rounded outward.
    """
    if not 0 <= hits <= n or n <= 0 or not 0 < risk < 1:
        raise ValueError("Invalid binomial sample")
    x = hits / n
    log_risk_per_trial = math.log(2 / risk) / n
    rad = math.sqrt(2 * log_risk_per_trial * min(x, 1 - x)) + 4 * log_risk_per_trial
    return [
        max(0.0, math.nextafter(x - rad, -math.inf)),
        min(1.0, math.nextafter(x + rad, math.inf)),
    ]
