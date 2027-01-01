"""Finite Fourier counts and a positive-band clock with prescribed accuracy."""

from cmath import exp
from math import log1p, pi, sqrt


def finite(n, d):
    vectors = [tuple(exp(-2j*pi*i*k/n)/sqrt(d) for k in range(d)) for i in range(n)]
    for k in range(d):
        for m in range(d):
            value = sum(v[k]*v[m].conjugate() for v in vectors)*d/n
            assert abs(value-int(k == m)) < 1e-12
    for i, v in enumerate(vectors):
        overlaps = [abs(sum(x*y.conjugate() for x, y in zip(v, w, strict=True)))**2
                    for w in vectors]
        assert abs(overlaps[i]*d/n-d/n) < 1e-12
        assert abs(sum(overlaps)*d/n-1) < 1e-12
        if n == d:
            assert max(overlaps[:i]+overlaps[i+1:]) < 1e-22
    assert all(abs(vectors[-1][k]*exp(-2j*pi*k/n)-vectors[0][k]) < 1e-12
               for k in range(d))


def positive_band(p):
    left, right = 0., 100.
    for _ in range(60):
        mid = (left+right)/2
        if mid*(1+mid)*log1p(1/mid)**2 < p:
            left = mid
        else:
            right = mid
    a = right
    action = a*(a+1)*log1p(1/a)-a
    # Separate midpoint integrals for norm, mean and single-count decoding.
    n = 8192
    xs = [(i+0.5)/n for i in range(n)]
    density = [a*(a+1)/(a+x)**2 for x in xs]
    assert abs(sum(density)/n-1) < 2e-8
    assert abs(sum(x*y for x, y in zip(xs, density, strict=True))/n-action) < 2e-8
    assert abs((sum(map(sqrt, density))/n)**2-p) < 2e-8
    assert abs((action+a)*log1p(1/a)-p) < 1e-13
    return action


if __name__ == "__main__":
    for size in (24, 25):
        finite(size, size)
    finite(25, 24)
    value = positive_band(0.98)
    assert 0.41 < value < 0.43
    print(f"Dimensions 24 and 25. Infinite count at 98% needs mean action {value:.9f} h.")
