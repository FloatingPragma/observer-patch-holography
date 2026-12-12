"""Interfere delivery and holding with a true vacancy and the original partner."""
import argparse
import cmath
import json
from math import asin, comb, log, pi, sqrt

import numpy as np

from . import gateway_pair as source

SHOTS = 2**32
STEP = 1/3


def prepare(key):
    """Check all collars and both signed directions of the delivered charge."""
    row = source.leads()[key]
    supplies = (6, 0) if row["birthThirds"] == 0 else (0, 6)
    lower = [t for t in source.route.repair_terms(*supplies) if t.right == 4]
    if (len({t.collar for t in lower}) != 2 or
            2*sum(t.amplitude**2 for t in lower) != 1 or
            any(t.left != 5 or t.flux != row["birthThirds"] for t in lower)):
        raise ValueError("Wrong partner or collar")
    out = source.route.swap_term(5, 0)
    back = source.route.swap_term(out.left, out.right, out.flux)
    if (out.left, out.right, out.flux) != (0, 5, row["firstOut"]) or back.flux != 0:
        raise ValueError("Unmatched return")
    return out.flux**2/36


def projection(same, excited):
    """Probability of the filter and of finding the original gateway symbol afterwards.

    'same' counts the stocks in the cell with the gateway's symbol before filtering.
    """
    if not 1 <= same <= 12:
        raise ValueError("Bad occupation")
    if excited:
        weight = (12-same)*5/132
        if not weight:
            raise ValueError("No marked mode in a uniform cell")
        return weight, ((same-1)+(12-2*same)*5/12)/10
    return same/12, same/12


def bridge(n, m, modes=(False, False)):
    """n and m count extra lowers on the eleven backing ports of A and B."""
    if not 0 <= n < 12 or not 0 <= m < 12:
        raise ValueError("Bad backing count")
    p = (n+1)*(12-m)/144
    a, ga = projection(12-n, modes[0])  # vacancy at A after delivery
    b, gb = projection(m+1, modes[1])   # lower at B after delivery
    q = a*b
    # Equal gateway symbols are fixed by the signed swap. Unequal symbols
    # either change branches or take the word out of the selected sectors.
    hold = ((n+1)*m+(11-n)*(12-m))/144
    sent = ga*(1-gb)+gb*(1-ga)
    return (p+q)/2, (p*hold+q*sent)/(p+q), 2*p*q/(p+q)


def quadratures(rng, baseline, contrast, angle, shots=SHOTS):
    # The initial odd projection gives a relative minus. Invert the phase
    # in each basis so the two diagonal contributions cancel.
    offsets = np.arange(4)*pi/2
    rates = (1+baseline-contrast*np.cos(offsets-angle))/2
    if np.min(rates) < -1e-14 or np.max(rates) > 1+1e-14:
        raise ArithmeticError("Invalid signed swap")
    return rng.binomial(shots, np.round(np.clip(rates, 0, 1), 10)).tolist()


def read(counts, shots=SHOTS):
    if len(counts) != 4 or any(not 0 <= c <= shots for c in counts):
        raise ValueError("Missing or invalid phase counts")
    v = complex(counts[2]-counts[0], counts[3]-counts[1])/shots
    radius = 2*sqrt(2)*(sqrt(log(2*8192/.01)/(2*shots))+1e-9)
    if abs(v) <= radius:
        raise ValueError("Unresolved interference")
    return v, asin(radius/abs(v))


def difference(zero, wait, field, duration, shots=SHOTS):
    a, da = read(zero, shots)
    b, db = read(wait, shots)
    phase = cmath.phase(b*a.conjugate())
    if duration <= 0 or abs(phase)+da+db >= pi:
        raise ValueError("Ambiguous clock")
    return [(phase+s*(da+db))/duration-field for s in (-1, 1)]


def compare(rng, field, n, m, modes=(False, False), *, gain=1., pulse=0., duration=STEP):
    keep, baseline, contrast = bridge(n, m, modes)
    zero = quadratures(rng, baseline, contrast, 0)
    phase = duration*(field+3*gain*sum(modes))+pulse
    wait = quadratures(rng, baseline, contrast, phase)
    # Condition on two initialized backing words. Count every subsequent
    # refused source, even swap and failed common selector.
    used = 8*SHOTS
    failed = []
    for chance in (keep, .5, .5):
        losses = int(rng.negative_binomial(used, chance))
        failed.append(losses)
        used += losses
    return dict(n=n, m=m, modes=modes, pulse=pulse, gain=gain, duration=duration,
                zero=zero, wait=wait, losses=failed,
                backing_weight=1/(comb(11, n)*comb(11, m)),
                energy=difference(zero, wait, field, duration))


def envelope(rows):
    return [min(r["energy"][0] for r in rows), max(r["energy"][1] for r in rows)]


def run(counts=False):
    rng = np.random.default_rng(source.route.LEAD+7)
    output = {}
    for key in source.RECEIVERS:
        field = prepare(key)
        bank = {(n, m): compare(rng, field, n, m) for n in range(12) for m in range(12)}
        # Calibrate the 23 first-row and first-column differences. The other
        # 121 comparisons test the independent-donor and receiver assumption.
        reported = []
        for n in range(1, 12):
            for m in range(1, 12):
                a, b, c, d = (bank[k]["energy"] for k in ((n, m), (n, 0), (0, m), (0, 0)))
                reported.append(dict(energy=[a[s]-b[1-s]-c[1-s]+d[s] for s in (0, 1)]))
        if any(not lo <= 0 <= hi for lo, hi in (r["energy"] for r in reported)):
            raise ArithmeticError("Non-additive transfer")
        tests = dict(
            vacant=bank[0, 0], balanced=bank[5, 6],
            receiver=compare(rng, field, 0, 0, (False, True)),
            slower=compare(rng, field, 0, 0, (False, True), gain=.5),
            donor=compare(rng, field, 5, 6, (True, False)),
            two=compare(rng, field, 5, 6, (True, True)),
            shorter=compare(rng, field, 5, 6, (True, True), duration=1/5),
            driven=compare(rng, field, 0, 0, pulse=pi/6),
        )
        copied = quadratures(rng, bridge(0, 0)[1], 0, 0)
        output[key] = dict(field=field, all=envelope(bank.values()), closure=envelope(reported),
                           tests=tests if counts else {k: v["energy"] for k, v in tests.items()},
                           copied=copied)
        if counts:
            output[key]["bank"] = list(bank.values())
    return output


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--counts", action="store_true")
    print(json.dumps(run(cli.parse_args().counts), allow_nan=False, indent=2))
