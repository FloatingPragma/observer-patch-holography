"""Enclose the Neumann ground-energy minimum by rational comparison."""

from fractions import Fraction as Q


def signs(xi, R=8, N=280):
    # y'' = x (x-2 xi) y, y(0)=1, y'(0)=0.
    # Integers scaled by n! b**n where xi=a/b, for Taylor terms at R.
    a, b = xi.numerator, xi.denominator
    B = [1, 0, 0, -2 * a * b * b * R**3]
    total, derivative = b**3 * 6 + B[3], 3 * B[3]
    for n in range(4, N + 1):
        term = (n - 2) * ((n - 3) * R**4 * b**4 * B[-4] - 2 * a * R**3 * b * b * B[-3])
        B.append(term)
        total = total * n * b + term
        derivative = derivative * n * b + n * term
    magnitude = 0
    factor = 1
    for j in range(4):
        magnitude = max(magnitude, abs(B[N - j]) * factor)
        factor *= (N - j) * b
    # At most 1/10 of the previous maximum per four new terms.
    assert 10 * (R**4 + 2 * xi * R**3) <= N * (N + 1)
    # sum 4*(N+4j)/10**j for j>=1 is 4*N/9 + 160/81.
    assert N >= 8 and abs(total) > magnitude
    assert abs(derivative) > N * magnitude
    return total > 0, derivative > 0


def check():
    lo = Q("0.76818365313916")
    hi = Q("0.76818365313917")
    assert signs(lo) == (True, True)
    assert signs(hi) == (False, False)
    assert hi < Q(4, 5)
    assert Q("0.29505306247510") < lo**2 / 2 < hi**2 / 2 < Q("0.29505306247514")
    print("The unmarked constant lies between", lo**2 / 2, "and", hi**2 / 2)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
