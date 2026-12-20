"""Bound the carried hand's rate and relative phases from opposed preparations.

The decoder consumes only probability brackets from delivered signs. Neither
link fields nor predicted probabilities enter. See RATE.md for hypotheses.
"""

import json
from hashlib import sha256
from math import isfinite

from flint import arb, ctx

DWELLS = (5, 6, 7)
CHARGES = (-1, 0, 1)
BITS = 21
PAD = 1e-9


def bounds(x):
    """Outward binary rounding, exact in a Python float for the ranges here."""
    if not x.is_finite():
        raise ValueError("unresolved interval")
    k = 2**40
    low = int((k*x.lower()).floor().unique_fmpz())
    high = int((k*x.upper()).ceil().unique_fmpz())
    if not -2**53 < low <= high < 2**53:
        raise ArithmeticError("interval outside exact output range")
    return [low/k, high/k]


def common(x, y, label):
    if not x.overlaps(y):
        raise ValueError(label)
    return x.intersection(y)


def fringe(probes):
    """Odd detector. z = conj(A) exp(i(relative phase - pi/2))."""
    p, h, n, k = probes
    c = 5*(p + n) - 4
    other = 5*(h + k) - 4
    both = common(c, other, "opposed preparations disagree")
    both = common(both, arb(0, 1), "triplet cosine out of range")
    re, im = p - n, k - h
    residue = re**2 + im**2 - (3 + 2*both)/5
    if not residue.contains(0):
        raise ValueError("inconsistent quadrature amplitude")
    return c, both, (re, im), dict(
        cosine_0_pi=bounds(c), cosine_quarter_three_quarters=bounds(other),
        cosine_combined=bounds(both), norm_residual=bounds(residue),
    )


def rate(c):
    """Three-dwell recurrence with arbitrary constant triplet angle at start."""
    if c[6].contains(0):
        raise ValueError("zero central cosine: choose another dwell")
    v = (c[5] + c[7]) / (2*c[6])
    v = common(v, arb(0.75, 0.25), "no rate in [0,2]")
    if not v < 1:
        raise ValueError("rate may vanish: phase inversion unresolved")
    return v.acos()*6 / arb.pi()


def start_angle(c, step):
    """Recover x6 modulo 2π when sin(step) is separated from zero."""
    s = (c[5] - c[7]) / (2*step.sin())
    if not (s**2 + c[6]**2).contains(1):
        raise ValueError("no constant starting phase")
    return angle(c[6], s)


def angle(re, im):
    """A real lift of the phase modulo 2π. Move the cut for negative real parts."""
    if re.contains(0) and im.contains(0):
        raise ValueError("unresolved phase")
    if re < 0:
        return arb.pi() + arb.atan2(-im, -re)
    return arb.atan2(im, re)


def phase(z, x):
    """Relative phase of the doublet, with the odd detector offset removed."""
    a = (5 - arb(5).sqrt())/10
    u, v = a + (1-a)*x.cos(), -(1-a)*x.sin()
    re, im = z
    # i z A = |A|² exp(i relative). The omitted divisor is positive.
    return angle(-re*v - im*u, re*u - im*v)


def cover(c, bits=BITS):
    """Outer cover of rates with the first turn fixed, retaining every alias."""
    scale = 2**bits
    step = arb.pi()/6
    stack = [(0, 2*scale)]
    kept = []
    while stack:
        lo, hi = stack.pop()
        mid = (lo+hi)/(2*scale)
        r = arb(mid, (hi-lo)/(2*scale))
        if any(not ((1+(t-1)*r)*step).cos().overlaps(ct) for t, ct in c.items()):
            continue
        if hi-lo > 1:
            pivot = (lo+hi)//2
            stack.extend(((pivot, hi), (lo, pivot)))
        elif kept and kept[-1][1] == lo/scale:
            kept[-1][1] = hi/scale
        else:
            kept.append([lo/scale, hi/scale])
    return kept


def analyse(brackets, depth=12, pad=PAD):
    """All inputs are dyadic brackets. Each endpoint gets a model error allowance."""
    if set(brackets) != {(t, q, j) for t in DWELLS for q in CHARGES for j in range(4)}:
        raise ValueError("incomplete or unexpected preparation set")
    if not isfinite(pad) or pad < 0 or not 1 <= depth <= 48:
        raise ValueError("bad calibration tolerance")
    with ctx.workprec(128):
        probabilities = {}
        for key, (lo, hi) in brackets.items():
            if not (0 <= lo < hi <= 1 and hi - lo == 2**-depth and
                    int(lo*2**depth) == lo*2**depth):
                raise ValueError("invalid bisection result")
            probabilities[key] = arb(lo).union(arb(hi)) + arb(0, pad)
        return _infer(probabilities, depth, pad)


def _infer(probs, depth, pad):
    per_q, rates, link = {}, {}, {}
    rho = (3 + arb(5).sqrt())/2
    for q in CHARGES:
        raw, c, z, info = {}, {}, {}, {}
        for t in DWELLS:
            raw[t], c[t], z[t], info[str(t)] = fringe(
                [probs[t, q, j] for j in range(4)]
            )
        opposed = rate(raw)
        free = rate(c)
        step = free*arb.pi()/6
        sixth = start_angle(c, step)
        ranges = cover(c)
        rates[q] = dict(opposed=opposed, free_start=free)
        if ranges:
            # Use the hull conservatively for differences and phase bounds.
            rates[q]["fixed_start"] = arb(ranges[0][0]).union(arb(ranges[-1][1]))
        for t in DWELLS:
            total = phase(z[t], sixth + (t-6)*step)
            info[str(t)]["relative_rad_free_start"] = bounds(total)
            if not ranges:
                continue
            x = (1 + (t-1)*rates[q]["fixed_start"])*arb.pi()/6
            residual = phase(z[t], x) + rho*x
            link[q, t] = arb.atan2(residual.sin(), residual.cos())
            info[str(t)]["residual_rad_fixed_start"] = bounds(link[q, t])
        per_q[str(q)] = dict(
            rate_opposed=bounds(opposed), rate_free_start=bounds(free),
            rate_fixed_start=ranges, x6_mod_turn_rad=bounds(sixth), dwell=info,
        )
    even = {
        key: bounds((rates[1][key] + rates[-1][key])/2 - rates[0][key])
        for key in rates[0] if key in rates[-1] and key in rates[1]
    }
    phases = {}
    for t in DWELLS:
        if "fixed_start" not in even:
            break
        changes = {}
        for label, d in (
            ("plus", link[1, t] - link[0, t]),
            ("minus", link[-1, t] - link[0, t]),
            ("sum", link[1, t] + link[-1, t] - 2*link[0, t]),
        ):
            changes[label] = bounds(arb.atan2(d.sin(), d.cos()))
        phases[str(t)] = changes
    return dict(
        depth=depth, probability_error=pad, cover_bits=BITS, charge=per_q,
        even_rate_change=even, fixed_start_phase_change_rad=phases,
    )


def report():
    from . import runs

    return dict(
        receipts=sha256(runs.BOOK.read_bytes()).hexdigest(),
        **analyse(runs.brackets(), depth=runs.DEPTH),
    )


if __name__ == "__main__":
    print(json.dumps(report(), allow_nan=False, indent=1))
