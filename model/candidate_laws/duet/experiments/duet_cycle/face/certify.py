"""Enclose the signs of four real return amplitudes by integer polynomial arithmetic."""

from collections import defaultdict
from fractions import Fraction

from .recover import layout, SIZES


def enclose(origin):
    # x_i=(924+30 t_i)/1000 with |t_i|<=1. D has the same diagonal
    # moments as I+(P-I)diag(x). Work with the latter and clear factors
    # of 3000 by degree in the Chebyshev recurrence.
    def zeros():
        return [defaultdict(int) for _ in range(20)]

    v = zeros()
    v[origin][()] = 1
    old = zeros()
    bounds = []
    for n in range(1, 7):
        out = zeros()
        for i, adj in enumerate(layout()[0]):
            f = 1 if n == 1 else 2
            for key, coeff in v[i].items():
                added = tuple(sorted(key + (i,)))
                out[i][key] += (3000 - 3 * 924) * f * coeff
                out[i][added] -= 90 * f * coeff
                for j in adj:
                    out[j][key] += 924 * f * coeff
                    out[j][added] += 30 * f * coeff
            for key, coeff in old[i].items():
                out[i][key] -= 3000**2 * coeff
        old, v = v, out
        if n in SIZES:
            c = v[origin][()]
            delta = sum(abs(val) for key, val in v[origin].items() if key)
            bounds.append(tuple(Fraction(c + s * delta, 3000**n) for s in (-1, 1)))
    return bounds


if __name__ == "__main__":
    for n, (a, b) in zip(SIZES, enclose(0), strict=True):
        print(n, float(a), float(b))
