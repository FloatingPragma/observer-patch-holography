"""Bounds for the full interacting finite box, with ball arithmetic."""

from itertools import product
from math import prod

from flint import arb, ctx

from ...........dynamics import PHASE_DENOMINATOR

# Enclose the independently measured electric price including both count errors.
PRICE_PAD = "0.000004"


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def symbol(address, shape):
    """Use trig balls for the current and the up-owner response."""
    if not any(address):
        return (arb(0),)*4, arb(0), arb(0)
    x, y, z = (2*arb.pi()*j/n for j, n in zip(address, shape, strict=True))
    c = (arb(2)/3).sqrt()
    split2 = 3+2*(x.cos()+y.cos()+(x-y).cos())
    h = ((x.sin()-y.sin()+2*(x-y).sin())/(3*arb(6).sqrt()),
         (x.sin()+y.sin())/(3*arb(2).sqrt()), c*z.sin(),
         (9-split2)/6+c*(1-z.cos()))
    e = dot(h, h).sqrt()
    a = 5-2*z.cos()
    if not (e > 0 and a*a > split2):
        raise ArithmeticError("Additional zero mode")
    return tuple(v/e for v in h), e, a/(a*a-split2)


def bounds(shape, pad=PRICE_PAD):
    if len(shape) != 3 or min(shape) < 1 or prod(shape) < 2:
        raise ValueError("Choose a nontrivial three-axis torus")
    with ctx.workprec(192):
        return enclose(shape, arb(9)/PHASE_DENOMINATOR+arb(0, pad))


def enclose(shape, price):
    grid = list(product(*map(range, shape)))
    vector, energy, green = zip(*(symbol(p, shape) for p in grid), strict=True)
    label = dict(zip(grid, range(len(grid)), strict=True))
    lower = arb(int(10000*min(map(float, energy[1:])))-1)/10000
    if not (price > 0 and lower > 0 and all(t > lower for t in energy[1:])):
        raise ArithmeticError("Check free complement")
    k = price/len(grid)
    centre = single = double = weighted_single = weighted_double = arb(0)
    mass = k*sum(g*d[3] for d, g in zip(vector, green, strict=True))
    shifts = []
    for j, p in enumerate(grid[1:], 1):
        diff = [label[tuple((x-y) % n for x, y, n in zip(p, q, shape, strict=True))]
                for q in grid]
        # Reverse the three odd entries for d(q-p). G(p-q) is even.
        lines = [1+dot(d, vector[t])-2*d[3]*vector[t][3]
                 for d, t in zip(vector, diff, strict=True)]
        structure = sum(lines)
        g = green[j]
        centre += g*structure
        # The two lines touching zero have the same energy. Their total
        # changes by at most twice the even component of the unit vector.
        lines[0] += 2*vector[j][3]
        double += (g*sum(lines))**2
        h = tuple(sum(d[i]*green[t] for d, t in zip(vector, diff, strict=True))
                  for i in range(4))
        perp2 = dot(h, h)-dot(h, vector[j])**2
        # The exact squared norm is nonnegative. Cover cancellation at zero.
        one = 2*((perp2+arb("1e-36")).sqrt()+g)**2
        single += one
        shifts.append((j, one, diff, lines))
    variance = k**2*(single+4*double)
    neutral = k*centre-2*mass
    added = neutral+mass
    ceiling = added+2*mass
    result = dict(shape=shape, linear=mass, neutral_trial=neutral, free_min=lower, variance=variance,
                  ceiling=ceiling, weight=None)
    if not (mass > 0 and variance > 0 and ceiling < lower):
        return result
    for j, one, diff, lines in shifts:
        weighted_single += one/(2*energy[j]-ceiling)
        # Convexity splits the double-excitation denominator over the two
        # transitions. The exchanged determinant has the same total energy.
        weighted = sum(line/(2*(energy[i]+energy[t])-ceiling)
                       for i, (line, t) in enumerate(zip(lines, diff, strict=True)))
        weighted_double += green[j]**2*sum(lines)*weighted
    r1 = k**2*(weighted_single+4*weighted_double)
    r0 = 2*r1
    spacing = 2*mass-r0
    result.update(correction=r1, coarse=variance/(2*lower-ceiling),
                  gap_low=mass-r1, gap_high=mass+r0, spacing=spacing,
                  next_charge=3*mass-r1)
    if not (spacing > 0 and mass > r1):
        return result
    e0 = r0/(2*lower-neutral)
    e1 = r1/(2*lower-added)
    mixing = r0/(4*mass)
    amplitude = ((1-e1)*(1-e0-mixing**2)).sqrt()-(e0*e1).sqrt()
    if not amplitude > 0:
        raise ArithmeticError("No amplitude bound")
    result["weight"] = amplitude**2
    return result


if __name__ == "__main__":
    for size in ((1, 1, 3), (1, 1, 4), (3, 3, 3), (4, 4, 4), (5, 5, 5), (6, 6, 6)):
        print(size, bounds(size))
