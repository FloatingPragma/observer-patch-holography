"""Check the two-band graviton comparison in GRAPHS.md. Python 3.10+, stdlib."""
from cmath import exp
from fractions import Fraction as F
from math import cos, factorial, hypot, pi, sin, sqrt


def disk(radius):
    for i in range(-radius, radius + 1):
        for j in range(-radius, radius + 1):
            if 0 < i * i + j * j <= radius * radius:
                yield i, j


def witness():
    """Prove that one entry suffices, with rational bounds on both sides."""
    # f = pi/4 + cos(x)/2. Normalized mean squares of sin and cos are 1/2.
    amplitude = F(1, 2)
    a = amplitude**2 / 2
    d = (1 + amplitude) ** 4 + a
    assert d == F(83, 16) and d**3 > 3**4
    count = len(list(disk(2)))
    gap = a / 2 - d / 16**2
    assert count == 12 and gap > 0
    upper_bound_on_rhs = count * gap**2 / (16 * 3)
    # ell=(0,1), k=(1,-1). J1(1/2)>1/4-1/128 by the alternating series.
    lo, hi = F(7, 5), F(3, 2)
    assert lo**2 < 2 < hi**2
    first = amplitude / 2
    lower_j1 = first - first**3 / 2
    lower_entry = (lo - 1) ** 2 / (4 * hi) * lower_j1**2
    assert lower_entry > upper_bound_on_rhs > 0
    print("Certified entry >", lower_entry, "> bound upper estimate", upper_bound_on_rhs)
    return count * float(gap) ** 2 / (16 * float(d) ** 0.75)


def bessel(order, z):
    """Direct power series, 0 <= z <= 1 and integer order >= 0."""
    term = (z / 2) ** order / factorial(order)
    total = term
    for j in range(1, 24):
        term *= -(z / 2) ** 2 / (j * (order + j))
        total += term
    return total


def compare(tilt, bound):
    # y integration is exact. For x use periodic trapezoidal quadrature.
    xs = [2 * pi * j / 256 for j in range(256)]
    values = [(x, pi / 4 + tilt * cos(x), -tilt * sin(x)) for x in xs]
    defect = norm = wrong = 0.0
    count = 0
    for a, b in disk(2):
        length = hypot(a, b)
        for i, j in disk(32):
            count += 1
            if j + b:
                continue
            k = hypot(i, j)
            m = i + a
            raw = flat = 0j
            for x, f, df in values:
                weight = exp(1j * (length * f - m * x))
                raw += (k - length + a * df) * weight
                flat += (k - length) * weight
            scale = 2 * sqrt(k * length)
            direct = raw / (len(xs) * scale)
            # Independent analytic Fourier coefficient after integration by parts.
            fourier = exp(1j * length * pi / 4) * (1j) ** abs(m)
            fourier *= bessel(abs(m), length * tilt)
            predicted = (k * length + a * i + b * j) * fourier / (length * scale)
            defect = max(defect, abs(direct - predicted))
            wrong = max(wrong, abs(flat / (len(xs) * scale) - predicted))
            norm += abs(direct) ** 2
    assert defect < 1e-12
    if tilt:
        assert norm > bound and wrong > 0.05
    else:
        assert norm < 1e-22 and wrong < 1e-12
    print(f"Tilt {tilt:g}, entries {count}, squared norm {norm:.11f}, "
          f"max error {defect:.3g}, dropping normal correction {wrong:.6f}")


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable all checks")
    bound = witness()
    compare(0.5, bound)
    compare(0.0, 0.0)


if __name__ == "__main__":
    main()
