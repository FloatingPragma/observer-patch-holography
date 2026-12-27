"""A finite certificate for a fixed boost and two native turns, in response space."""

from fractions import Fraction

from flint import arb, ctx

from .return_rule import D, M, inner
from .steering_prediction import G


def witness(d=D, projection=M[5]):
    """Half trace of the commutator for a two-place rotation around port 5."""
    cosine = -(1+5*G)/4
    overlap = cosine*d+(1-cosine)*projection*projection
    t = 1-2*(d*d-overlap*overlap)/((1-d)*(1-d))
    triple = 4*t*t*t-3*t
    return t, 8*(1-triple*triple)/((1+t)*(1-d))


def boost(time, vector, axis=M):
    """Normalized action on intensities and the six signed contrasts."""
    d = inner(axis, axis)
    x = inner(axis, vector)
    return (((1+d)*time+2*x)/(1-d),
            tuple(v+2*(time+x)*m/(1-d) for v, m in zip(vector, axis, strict=True)))


def small_angles():
    """Enumerate possible reduced multiples if neither commutator contracts."""
    return tuple(sorted({Fraction(j, q) for q in range(2, 15) for j in range(1, q)}))


def certificate():
    """Reject every simultaneous exceptional pair with outward interval bounds."""
    with ctx.workprec(160):
        lo, hi = arb(39)/100, arb(45)/100
        low, high = (arb(57)/100)**2, (arb(624)/1000)**2
        y_min, y_max = (lo-high)/(1-lo), (hi-low)/(1-hi)
        a, b = (5-arb(5).sqrt())/4, (5+arb(5).sqrt())/4
        traces = []
        for f in small_angles():
            angle = arb.pi()/f.denominator
            t = (angle*f.numerator).cos()
            if t < 1-2*(hi/(1-hi))**2 or 8*angle.sin()**2 < (1-hi)*(1+t):
                continue
            traces.append(t)
        checked = 0
        for t in traces:
            u = (1-t)/(2*a)
            for s in traces:
                v = (1-s)/(2*b)
                y_squared = (u-v)/(b-a)
                if y_squared < y_min**2 or y_squared > y_max**2:
                    continue
                if not y_squared > 0:
                    raise ArithmeticError("Unresolved positive denominator")
                y = y_squared.sqrt()
                x = (u+a*y_squared)/(2*y)
                d = x/(1+x)
                p = (x-y)/(1+x)
                if not (d < lo or d > hi or p < low or p > high):
                    raise ArithmeticError("Unresolved simultaneous exception")
                checked += 1
        return len(small_angles()), len(traces)**2, checked


if __name__ == "__main__":
    print("Half trace and squared contraction in Q(sqrt(5))")
    print([x.coefficients() for x in witness()])
    print("Angles, possible pairs, pairs needing the second test", certificate())
