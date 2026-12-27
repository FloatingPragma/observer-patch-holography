"""Bounds from two sign means, with no B dial response in the calibration."""

from flint import arb, ctx


def band(counts):
    minus, plus = counts
    n = minus+plus
    radius = (2*arb(880).log()/n).sqrt()
    value = arb(plus-minus)/n
    return (value-radius).union(value+radius)


def score(g, alpha, hand, n, linear=False):
    if not n:
        return arb(1)
    if hand == "A":
        return (n*alpha).cos()
    s = (1+g)/2
    a = s.sqrt()
    sign = 1 if hand == "plus" else -1
    r2 = (1+g*g+sign*g*(1-g*g))/2
    b = r2.sqrt()
    projection = g*g if sign == 1 else g
    z = projection*projection/r2
    ratio = b/a if linear else b.atanh()/a.atanh()
    return z+(1-z)*(n*alpha*ratio).cos()


def ranges(pilot, linear=False):
    with ctx.workprec(128):
        g = band(pilot["initial"]["contrast"])
        x = band(pilot["initial"]["angle"])
        if not (g > 0 and g < 1 and x > -1 and x < 1):
            raise ValueError("Inconclusive calibration")
        # Cover the full pilot rectangle. Reduce repeated-variable interval inflation.
        edge = [g.lower()+(g.upper()-g.lower())*i/64 for i in range(65)]
        alpha = x.acos()
        out = {}
        for hand in ("A", "plus", "minus"):
            row = []
            for n in range(4):
                result = None
                for a, b in zip(edge, edge[1:]):
                    value = score(a.union(b), alpha, hand, n, linear)
                    result = value if result is None else result.union(value)
                row.append(result)
            out[hand] = row
        return out
