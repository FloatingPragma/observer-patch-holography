"""Infer a relative clock rate using only the two terminal charge proportions per window."""

import json
from pathlib import Path

from flint import acb, arb


def speed(slot, tick):
    """Real projection of the squared rate up to one common factor."""
    # Evaluate at the centre, then enclose the derivative on the entire box.
    # Avoid paying separately for the slot in the two factors c² and d.
    s, t = slot.mid(), tick.mid()
    centre = s/(1-t)**2 - s/(1-s)
    ds = 1/(1-tick)**2 - 1/(1-slot)**2
    dt = 2*slot/(1-tick)**3
    value = (centre + ds*(slot-s) + dt*(tick-t)).real
    if not abs(value) > 0:
        raise ValueError("Unresolved clock scale.")
    return value


def read(hits, n):
    if n <= 0 or sum(map(len, hits.values())) > 55:
        raise ValueError("Check the simultaneous sampling budget.")
    width = (arb(16)/n).sqrt() + arb("2e-11")

    def observed(k):
        for a in hits[k]:
            if not isinstance(a, int) or not 0 <= a <= n:
                raise ValueError("Invalid charge count.")
            yield arb(a)/n + arb(0, width)

    single, = observed("single")
    half = .5 - 2*(single-.5)**2
    if not half > 0:
        raise ValueError("No visible interference.")
    # Cosines on two calibrated open fringes in the upper half circle.
    x, y = [v/half-1 for v in observed("empty")]
    u, v = [(1-z*z).sqrt() for z in (x, y)]
    det = y*u - x*v
    if not abs(det) > .9:
        raise ValueError("The reference delays do not separate the two quadratures.")

    def fringe(key):
        a, b = [v/half-1 for v in observed(key)]
        # Enclose a correction to the centre solution. This keeps the
        # shared calibration terms in the residual of each linear equation.
        z = acb((u*b-v*a)/det, (x*b-y*a)/det).mid()
        r = a - x*z.real + u*z.imag
        s = b - y*z.real + v*z.imag
        return z + acb((u*s-v*r)/det, (x*s-y*r)/det)

    if 0 not in fringe("marked"):
        raise ValueError("Intermediate charge reading retained a fringe.")
    pair = fringe("pair")
    results = {}
    for key in hits:
        if not key.endswith("/tick"):
            continue
        name = key.removesuffix("/tick")
        slot = fringe(name + "/slot")
        tick = fringe(key)
        c = (1-pair)*slot / ((1-slot)*pair)
        d = (((1-slot)/(1-tick))**2 - (1-slot))/slot
        if not all(0 in t.imag and t.real > 0 and not t.real > 1 for t in (c, d)):
            raise ValueError("The endpoint fringes fail the renewal model.")
        # Squaring loses a sign. Check the original generating function.
        root = (1 - (1-d.real)*slot).sqrt()
        if not (root.real > 0 and (1-tick).overlaps((1-slot)/root)):
            raise ValueError("The recovered branch does not give the observed tick.")
        if not (tick*tick).overlaps(fringe(name + "/held")):
            raise ValueError("The two-tick return violates the independent restart.")
        results[name] = c.real, d.real, speed(slot, tick)
    return results


def rates(data):
    answers = read(data["hits"], data["trials"])
    result = {}
    for name, (_, _, reading) in answers.items():
        scheme, drive = name.split("/")
        if drive != "vacuum":
            result[name] = reading / answers[scheme + "/vacuum"][2]
    return result


if __name__ == "__main__":
    record = json.loads(Path(__file__).with_name("returns.json").read_bytes())
    for name, rate in rates(record).items():
        print(name, "squared rate change in ppb", ((rate-1)*10**9).str(10, more=True))
