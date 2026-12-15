"""Forecast a new instrument from the zero-bias middle counters on the original guide."""

from math import comb, sin, sqrt

from ..matched_supply import arrival


# In order from the far left to the far right. Change all fields at count 73.
FIRST = (1, -2, 0, 3, 1, -1)
SECOND = (-2, 1, 3, -1, 0, 2)
TURN = 73
TRIALS = 64_000_000
SEED = 1163
PROBE_SEED = 1171
PROBE_COUNTS = (1, 2, TURN, 307, 308)
CHARGE_SEED = 1181
CHARGE_TRIALS = 2**29
STEP = 4
ORDER = 6
LIMIT = .64


def weights(order=ORDER):
    return [2*(-1)**(j+1)*comb(2*order, order-j)/(j*comb(2*order, order))
            for j in range(1, order+1)]


ECHO_SEED = 1193
ECHO_TRIALS = 2**29
ECHO_ORDER = 128
ECHO_LIMIT = 2.4


def echoes():
    rows = []
    for r in arrival.forecast(arrival.clocks()):
        if r["field"]:
            continue
        s = r["side"]
        first, stop = r["checks"]
        mid, far = (1, 0) if not s else (4, 5)
        for contact, bank, i, share in ((mid, first, 1, 0), (mid, first, 1, .5),
                                        (far, stop, 2, 0)):
            w, radius = bank["work"], bank["radius"]
            rows.append(dict(contact=contact, tick=bank["tick"], share=share,
                             value=w[i]+share*w[3], tolerance=(1+share)*radius))
    return rows


def forecast():
    middle = arrival.clocks()
    targets = arrival.forecast(middle)
    rows = []
    for r in targets:
        if r["field"]:
            continue
        side = r["side"]
        paid, = [a for a in middle["rows"] if a["paid"] and not a["field"] and a["side"] == side]
        lo, hi = r["price"]
        a, b = [v/sqrt(2) for v in paid["price"]]
        # The lower line obeys (g-m)home = g tip.
        u, v = 1-hi/a, 1-lo/b
        if not (0 < u < v < 1 and r["reached"]):
            raise ValueError("Missing or unresolved lower mode")
        p = u*u/(1+u*u), v*v/(1+v*v)
        end = r["checks"][-1]
        q, eps = end["occupancy"][-1], end["tolerance"]
        if end["tick"] <= TURN:
            raise ValueError("No second exposure")
        rows.append(dict(side=side, tick=end["tick"], price=r["price"], far=(q-eps, q+eps),
                         tip=(p[0]*(q-eps), p[1]*(q+eps)),
                         work=(lo*(q-eps), hi*(q+eps))))
    return rows


def driver(cal):
    """The colour has two more squared field units at R, regardless of occupancy."""
    x, y = cal["gain"]
    a, b = [v/9 for v in cal["colour"]["field"]]
    g, z = (x+y)/2, (a+b)/2
    r = sqrt(g*g+z*z)
    return [dict(tick=t, rate=(g*sin(t*r)/r)**2, tolerance=t*(y-x+b-a)+1e-8)
            for t in PROBE_COUNTS]
