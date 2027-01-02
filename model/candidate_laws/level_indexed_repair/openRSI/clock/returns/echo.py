"""Exact controls for a change of clock and the two return flights."""

from fractions import Fraction as Q


def check(rate, delta, start, hold):
    # A constant reduced rate after phase zero saturates the inequalities.
    # This transfer map is an algebraic control, not a field solution.
    def S(u):
        return min(u, rate * u)

    def inverse(u):
        return max(u, u / rate)

    def registered(u, length):
        light = u + length
        target = S(light - length) + length
        wait = inverse(target) - light
        assert wait >= 0
        assert S(light + wait) == target
        return light + wait, wait, target - S(light)

    a = inverse(start)
    b, w1, g1 = registered(a, delta)
    c = inverse(S(b) + hold)
    d, w2, g2 = registered(c, 2 - delta)
    assert S(d) - S(a) - (S(c) - S(b)) == 2
    assert w1 + w2 == 2 * (1 / rate - 1)
    assert g1 + g2 == 2 * (1 - rate)
    assert max(g1, g2) >= 1 - rate
    # With first light taken as receipt instead, use the same proper wait.
    b = a + delta
    c = inverse(S(b) + hold)
    d = c + (2 - delta)
    assert S(d) - S(a) - (S(c) - S(b)) == 2 * rate
    # A first arrival before onset needs no correction if both events are early.
    assert registered(Q(-4), delta) == (-4 + delta, 0, 0)
    assert registered(-delta / 2, delta)[0] == inverse(delta / 2)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    count = 0
    for gamma in (Q(1), Q(99, 100), Q(2, 3), Q(1, 2)):
        for i in range(21):
            for start in (Q(0), Q(3, 2)):
                for wait in (Q(0), Q(1), Q(7, 3)):
                    check(gamma, Q(i, 10), start, wait)
                    count += 1
    print(count, "direct and registered returns")
