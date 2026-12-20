"""Audit small weighted tests using a power of an integer polynomial."""

from fractions import Fraction


def rounded_tail(n, prob, weights, threshold):
    """Round each favourable probability up to the nearest millionth.

    For g the product of the single-draw numerators and f = g**n,
    g f' = n g' f gives a short exact recurrence even for large n.
    """
    base = 1_000_000
    g = [1]
    for p, w in zip(prob, weights, strict=True):
        if not (0 <= p < 1 and w >= 1):
            raise ValueError('invalid weighted count')
        u, v = float(p).as_integer_ratio()
        q = (base*u+v-1)//v
        w = int(w)
        terms = [0]*(len(g)+w)
        for i, t in enumerate(g):
            terms[i] += (base-q)*t
            terms[i+w] += q*t
        g = terms
    if g[0] == 0:
        raise ValueError('rounded to certainty')
    f = [g[0]**n]
    for k in range(1, (len(g)-1)*n+1):
        a = sum(((n+1)*j-k)*g[j]*f[k-j] for j in range(1, min(k+1, len(g))))
        coefficient, remainder = divmod(a, k*g[0])
        if remainder or coefficient < 0:
            raise ArithmeticError('invalid polynomial coefficient')
        f.append(coefficient)
    total = base**(n*len(prob))
    if sum(f) != total:
        raise ArithmeticError('invalid integer mass')
    return Fraction(sum(f[threshold:]), total)
