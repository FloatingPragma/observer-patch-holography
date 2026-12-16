"""Fresh binary counts for clock, two calibrated work effects and signed tags."""

from math import asin, cos, log, pi, sqrt

import numpy as np

from ...interchange.reserve import switch


N = 2**36
RISK = .00025
RADIUS = sqrt(log(2/RISK)/(2*N))


def event(rng, probability):
    if not 0 <= probability <= 1:
        raise ValueError("Check probability")
    hits = int(rng.binomial(N, probability))
    return dict(hits=hits, interval=[max(0., hits/N-RADIUS), min(1., hits/N+RADIUS)])


def meets(a, b):
    return max(a[0], b[0]) <= min(a[1], b[1])


def forecast(interval, step):
    a, b = [2*step*x for x in interval]
    corners = [cos(a)**2, cos(b)**2]
    for k in range(int(2*a/pi)+1, int(2*b/pi)+1):
        corners.append(float(1-k % 2))
    return [min(corners), max(corners)]


def clock(rng, work, returns, response, actual):
    firing = event(rng, work["firing"])
    angle = [asin(sqrt(x)) for x in firing["interval"]]
    held = event(rng, work["field"])
    extra = event(rng, work["motion"]/2)
    bill = [a+2*b for a, b in zip(held["interval"], extra["interval"])]
    checks = {}
    for step in (16, 32):
        prediction = forecast(angle, step)
        trial = event(rng, returns[step]["start"])
        checks[step] = dict(prediction=prediction, observed=trial,
                            agrees=meets(prediction, trial["interval"]))
    gradient = event(rng, sum(actual)/2)
    return dict(first=firing, angle=angle, field=held, extra=extra, work=bill, returns=checks,
                compatible=meets(angle, bill), mixed=gradient,
                mixed_ok=meets(response["prediction"], gradient["interval"]))


def order(rng, result):
    # Score the unconditional difference of the two event rates.
    weight = result["weight"]
    acceptance = result["amplified"]
    trials = []
    for score in result["scores"]:
        p = acceptance*(1+score)/(2*weight)
        q = acceptance*(1-score)/(2*weight)
        high, low, missed = rng.multinomial(N, [p, q, 1-p-q])
        margin = 2*weight*RADIUS
        signal = float(weight*(high-low)/N)
        trials.append(dict(counts=[int(x) for x in (high, low, missed)],
                           interval=[signal-margin, signal+margin]))
    return dict(trials=trials, parked=acceptance*result["fixed"],
                bypass=acceptance*result["bypass"])


def credit(price, back, estimate):
    """Fixed-credit pair test, including the cost of the uniform or weighted return."""
    if not estimate[0] < price < estimate[1]:
        raise ValueError("Work interval misses the admitted line")
    lower = 2*estimate[0]+back
    upper = 2*estimate[1]+back
    result = {}
    for key, amount in (("low", lower), ("high", upper)):
        step = (upper-lower)/2
        for name, a, b in (("ordinary", 0., 0.), ("more", step, step),
                           ("opposite", step, -step)):
            u = switch([[1.]], [0.], [(price+a)+(price+b)+back], amount)
            np.testing.assert_allclose(u.conj().T @ u, np.eye(len(u)), rtol=0, atol=1e-14)
            flags = [0., None]
            if len(u) == 2:
                up = u @ [1., 0.]
                down = u.conj().T @ [1., 0.]
                flags = [float(abs(v[0])**2) for v in (up, down)]
            result[key+"_"+name] = flags
    return dict(bridge=back, low=lower, high=upper, flags=result)
