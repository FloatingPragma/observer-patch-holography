"""A nine-cell transfer matrix for the one-gap monitored comparison.

All determinant signs, spectral brackets and charge coefficients are rational.
"""
from fractions import Fraction as F
from itertools import accumulate, product
from math import factorial, lcm

I = range(3)
S = range(6)
UNIT = 10**65
CONTACT = [[125,-1,0],[-1,126,-1],[0,-1,125]]  # eighteenths


def charge_words(p, minority):
    for weak in product(I, repeat=3):
        yield [1 if j != weak[g] else -3*int((g == minority) == p)
               for g in I for j in I]


def electric(p, b):
    """Each weak location in each triple is uniformly distributed."""
    averages = []
    for minority in I:
        words = list(charge_words(p, minority))
        columns = [list(accumulate(w)) for w in words]
        assert len(columns) == 27 and all(row[-1] == 3*p for row in columns)
        averages.append([sum((b+v)**2 for v in col)*F(1,27) for col in zip(*columns)])
    return averages


def contact(j):
    if j == 3:
        return [[9,-1,0],[-1,9,0],[0,0,8]]
    if j == 6:
        return [[8,0,0],[0,9,-1],[0,-1,9]]
    return [[18*int(i == k) for k in I] for i in I]


def blocks(p, duty):
    b = F(-3*p, 2)
    costs = electric(p, b)
    assert [[sum(contact(g)[i][k] for g in range(1,9)) for k in I] for i in I] == CONTACT
    result = []
    for g in range(9):
        h = [[F(CONTACT[i][k] - (contact(g)[i][k] if g else 0), 18) for k in I] for i in I]
        for i in I:
            span = costs[i][:8] + ([costs[i][g-1]] if g else [])
            h[i][i] += 17*(1+bool(g)) + duty*sum(v-b*b for v in span)/18
        result.append(h)
    return result


def trace_product(a, b):
    return sum(a[i][j]*b[j][i] for i in S for j in S)


def coefficients(h, numer, den):
    """Scaled coefficients in t = 1−cos(k) of z^-3 det(zI-T), z=exp(ik)."""
    eye = [[int(i==j) for j in S] for i in S]
    top, bottom = eye[:3], eye[3:]
    for row in h:
        op = [[2*(row[i][j] - int(i==j)*numer) for j in I] for i in I]
        top, bottom = ([[sum(op[i][k]*top[k][j] for k in I) - den*bottom[i][j]
                        for j in S] for i in I], [[den*v for v in line] for line in top])
    t = top + bottom
    d = den**9
    t2 = [[sum(t[i][k]*t[k][j] for k in S) for j in S] for i in S]
    a = sum(t[i][i] for i in S)
    b = sum(t2[i][i] for i in S)
    c = trace_product(t, t2)
    # Symplectic reciprocity and the first three Newton identities.
    return [6*d**3*u - 6*a*d*d*v + 3*(a*a-b)*w*d - (a**3-3*a*b+2*c)*int(i == 0)
            for i, (u,v,w) in enumerate(zip((2,-18,24,-8), (2,-8,4,0), (2,-2,0,0)))]


def pencil(block):
    """Exact polynomial in E−24. Each transfer entry has degree at most nine."""
    den = lcm(*(v.denominator for r in block for line in r for v in line))
    h = [[[int(v*den) for v in line] for line in row] for row in block]
    table = [coefficients(h, (24+j)*den, den) for j in range(28)]
    result = [[0]*28 for _ in range(4)]
    poly = [1]
    for j in range(28):
        for row, value in zip(result, table[0]):
            for i, c in enumerate(poly):
                row[i] += value*c*(factorial(27)//factorial(j))
        table = [[b-a for a,b in zip(l,r)] for l,r in zip(table,table[1:])]
        poly = [a-j*b for a,b in zip([0]+poly,poly+[0])]
    return result


def level(block, poly, t):
    """Isolate and certify the lowest eigenvalue with exact determinant signs."""
    # Relative to the two outer compact diagonals, the rest of the spectrum is bounded.
    tau = min(block[0][0][0],block[0][2][2])-F(1,8)
    assert block[0][0][2] == 0 and F(1,8)*(F(123,4)-tau) > F(1,2)
    for row in block[1:]:
        for i in I:
            assert row[i][i]-sum(abs(row[i][j]) for j in I if i != j)-1 >= F(123,4)
    den = t.denominator
    nums = [sum(c*t.numerator**j*den**(3-j) for j,c in enumerate(column))
            for column in zip(*poly)]
    whole = [v*UNIT**(27-i) for i,v in enumerate(nums)]

    def value(n):
        answer = 0
        for v in reversed(whole):
            answer = answer*(n-24*UNIT)+v
        return answer

    lo, hi = 0, int(tau*UNIT)
    first = value(lo)
    assert first * value(hi) < 0
    while hi-lo > 1:
        mid = (lo+hi)//2
        sign = value(mid)*first
        if sign == 0:
            return (F(mid,UNIT),)*2
        if sign > 0:
            lo = mid
        else:
            hi = mid
    return F(lo,UNIT), F(hi,UNIT)


def dial(n):
    a,b = 1,0
    for _ in range(n):
        a,b = 99*a-20*b,20*a+99*b
    return F(2*a,101**n)


def bands(p, duty):
    h = blocks(p, duty)
    poly = pencil(h)
    return [level(h, poly, 1-dial(j)/2) for j in range(4)], poly
