"""Lattice count and exact continuum volume of the paired hexagonal cone."""

from collections import Counter
from fractions import Fraction as F


def first(s, u):
    """Minimum arm w on the cone, retaining the lattice congruence."""
    bound = max(0, 2*abs(u)-3*s, (2*abs(u)-s+2)//3)
    return bound+(s-2*u-bound) % 4


def count(S, W):
    """Sum over the possible transverse offsets of the two arms."""
    assert min(S, W) >= 0 and S % 2 == W % 2
    total = 0
    limit = min(S+6*W, 3*S+2*W)//4
    for s in range(S+1):
        need = Counter()
        for u in range(limit+1):
            cost = first(s, u)+first(S-s, -u)
            if cost <= 2*W:
                need[cost] += 2 if u else 1
        for a, m in need.items():
            for b, n in need.items():
                spare = 2*W-a-b
                assert spare % 4 == 0
                total += m*n*max(0, 1+spare//4)
    return total


def breaks(t, S):
    """Images of the four hinges of G under the cost map."""
    def cost(h, x):
        return max(F(0), (x-h)/3, x-3*h)
    corners = sorted((t, S-t, 4*t, 4*(S-t)))
    return [(cost(t, x)+cost(S-t, x))/2 for x in corners]


def volume(S, W):
    """Lebesgue volume before the common lattice density factor of one half."""
    assert min(S, W) >= 0
    S, W = F(S), F(W)
    if S == 0 or W == 0:
        return F(0)
    total = F(0)
    # Changes in the inverse slopes as each successive hinge is crossed.
    for left, right, jumps in (
        (F(0), S/5, (6, -4, F(-1, 2), F(-1, 2))),
        (S/5, S/2, (6, -3, F(-3, 2), F(-1, 2))),
    ):
        def knots(t):
            z = breaks(t, S)
            return z+[a+b for a in z for b in z]

        def section(t):
            terms = list(zip(breaks(t, S), jumps, strict=True))
            single = sum(c*max(F(0), W-a)**2 for a, c in terms)
            double = sum(c*d*max(F(0), W-a-b)**3 for a, c in terms for b, d in terms)
            return t*t*W + t*single + double/6

        cuts = {left, right}
        for a, b in zip(knots(left), knots(right), strict=True):
            if min(a, b) < W < max(a, b):
                cuts.add(left+(right-left)*(W-a)/(b-a))
        cuts = sorted(cuts)
        for a, b in zip(cuts, cuts[1:]):
            # Simpson is exact on each cubic. Double by reflection in S/2.
            total += (b-a)*(section(a)+4*section((a+b)/2)+section(b))/3
    return total


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for tip in ((4, 4), (8, 2), (8, 0), (2, 8)):
        print(tip, volume(*tip), [count(tip[0]*n, tip[1]*n) for n in (1, 2, 4, 8, 16, 32)])
