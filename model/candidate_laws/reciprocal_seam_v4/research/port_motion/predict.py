"""Forecast the new bank from the two neutral calibrations and the old source records."""

from math import hypot, sqrt

import numpy as np

from ..pair_guide import balance, orientation, plan

STOPS = (1, 11, 140, 308)
TRIALS = 2**30
SEED = 1277
START = 0
PROBE_COUNT = 140
PROBE_SEED = 1279


def forecast():
    # The earlier coupled launch is unchanged up to and including the near rotation.
    account = balance.sample()
    cal = account["calibration"]
    g = sum(cal["gain"])/2
    z = sum(cal["unit"])/2
    radius = (cal["gain"][1]-cal["gain"][0])+4.5*(cal["unit"][1]-cal["unit"][0])
    c = sqrt((5+sqrt(5))/10)
    r = hypot(c*g, 4.5*z)
    m, h = g+4.5*z-r, g+4.5*z+r
    rows = []
    for trial in account["rows"]:
        if trial["even"]:
            continue
        for side, arm in enumerate(trial["arms"]):
            # The diagonal terms are unchanged. Only the exchange visibility falls to c.
            click, tip = np.asarray(arm["meters"])/plan.TRIALS
            mean = g*(1-c+2*c*click)+9*z*tip
            sign = 1-2*click
            signal = g*(1-c)*sign
            width = (1-c)*(2*g*account["error"]+radius)+1e-8
            error = (2*g+9*z)*account["error"]+2*radius+1e-8
            upper = (mean-m)/(h-m)
            spread = (error+radius)/(h-m-2*radius)
            tests = []
            for t in STOPS:
                a, b = [plan.arrival(price, g, t) for price in (m, h)]
                p = (1-upper)*a+upper*b
                bound = spread+2*t*(radius+(cal["gain"][1]-cal["gain"][0]))+1e-7
                tests.append(dict(count=t, far=(p-bound, p+bound)))
            rows.append(dict(load=trial["load"], side=side, work=(mean-error, mean+error),
                             direct=(sign-2*account["error"], sign+2*account["error"]),
                             switch=(signal-width, signal+width),
                             per_excess=3*(2*side-1),
                             upper=(upper-spread, upper+spread), stops=tests))
    return dict(price=(m-radius, m+radius), higher=(h-radius, h+radius), rows=rows,
                gain=cal["gain"], comparison=orientation.forecast()["rows"])


def ports(vectors):
    """The prediction uses the measured unit bearings, with no weak matrix or lift."""
    dot = vectors @ vectors.T
    return dict(kept=1/6, order_success=1/81, order_plus=dot**2,
                overlap=(1+dot)/2, far_weight=(1+dot[START])/12)
