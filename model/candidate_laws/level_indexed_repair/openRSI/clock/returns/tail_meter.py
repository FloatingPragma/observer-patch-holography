"""Exact controls on the exponential scale for a registered two-clock comparison."""

from fractions import Fraction as Q
from itertools import product


def test(m, n, y):
    # b = 64 log(2), directional phase increment m/64.
    # y_i = F(u_i)/b in the tail. Clock differences are represented
    # by their exponentials. No rounded logarithms enter the identities.
    delta = Q(m, 64)
    x = [Q(i, 64) for i in y]
    send = [v / x[0] for v in x]
    receive = [(v + delta) / (x[0] + delta) for v in x]
    # Fixed registration contributes the same factor to every arrival.
    register = [v * n for v in receive]
    h, k = send[1], send[2] / send[1]
    a, c = register[1] / register[0], register[2] / register[1]

    def ratio(power):
        return ((1 - a**-power) / (1 - h**-power)) * ((k**power - 1) / (c**power - 1))

    assert ratio(1) == 1
    if m:
        assert 1 < a < h and 1 < c < k and ratio(2) > 1
    else:
        assert a == h and c == k and ratio(2) == 1

    # Relative to the early contact, registration cancels in H.
    H = [(1 + delta / v) / 2**m for v in x]
    r = 1 / h
    inferred = (H[1] - r * H[0]) / (1 - r)
    assert inferred == Q(1, 2**m)
    # Predict the third registration from its issue and two previous pairs.
    pred = register[0] + (register[1] - register[0]) * (send[2] - 1) / (h - 1)
    assert pred == register[2]
    assert pred != register[2] * Q(1025, 1024)
    # Vary the wait only at the early contact by log(2)/b.
    # Both H values halve, faking an extra 1/64 of phase increment.
    assert (H[1] / 2 - r * H[0] / 2) / (1 - r) == Q(1, 2 ** (m + 1))
    return inferred


def controls():
    count = 0
    for total, n in product((1, 2, 7, 32), (Q(1), Q(5, 4), Q(4))):
        for m in range(total + 1):
            left = test(m, n, (3, 8, 17))
            right = test(total - m, 2 * n, (5, 9, 16))
            assert left * right == Q(1, 2**total)
            count += 1
    assert count == 138
    print(count, "two-way tail comparisons and altered-registration controls")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    controls()
