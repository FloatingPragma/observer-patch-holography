"""Exact certificate for the conditional two-trip bound in COAST.md."""

from fractions import Fraction as F

# FRONTS.md counts in sender, receiver order. The two clock gains cancel.
COUNTS = ((132, 180), (132, 180))
Q = F(15, 11)
L = Q**2


def h(z):
    return z**2 * (2 + z) * (1 - z) / (1 + z)


def slope(z):
    return 4 - z - 6 * z**2 - 3 * z**3


def t_cube(u):
    ratio = (3 * u - u**3) / 2
    return (L - 1) * ratio / (L - ratio)


def peak(u, t):
    return 3 * L * (1 + t) / ((3 - u**2) * (1 + t + t**2))


def squared_lapse(y, mass, x):
    return 1 - mass / y - x * y**2


def gamma_squared(v):
    return 1 / (1 - v**2)


def certificate():
    (s1, r1), (s2, r2) = COUNTS
    assert F(r1 * r2, s1 * s2) == L > F(3, 2)
    assert 1 - 1 / Q == F(4, 15)
    assert slope(F(1, 2)) > 0 > slope(F(3, 4))
    lo, hi = F(".4902073535382"), F(".4902073535383")
    tl, tu = F(".7891268885542882"), F(".7891268885542883")
    sl, su = F(".7891268885543578"), F(".7891268885543579")
    assert 0 < lo < hi < F(1, 2) < F(3, 4) < tl < tu < sl < su < 1
    assert tl**3 < t_cube(lo) < tu**3
    assert sl**3 < t_cube(hi) < su**3
    assert h(lo) < h(tu) and h(hi) > h(sl)
    # u and t increase together. The two arguments of peak act oppositely.
    low, high = F("1.4995060579034"), F("1.4995060579036")
    assert low < peak(lo, su) < peak(hi, tl) < high < F(3, 2)
    assert (3 - lo**2) / 2 < F("1.38") < low
    assert gamma_squared(F(".5771600568289")) < low
    assert high < gamma_squared(F(".5771600568291"))
    print("Sharp infimum of v in (0.5771600568289, 0.5771600568291)")


def control():
    u, k = F(1, 2), F(2)
    x, a, b = F(1, 12), F(4576, 6807), F(0)
    assert k * u == 1 and 3 * x == u**2
    assert 0 < a < 1 - x and 3 * u * a / 2 == t_cube(u)
    inner = squared_lapse(1, a, x)
    ra = squared_lapse(k, a, x) / inner
    rb = squared_lapse(1, b, x) / squared_lapse(k, b, x)
    assert ra == F(1800, 1331) and rb == F(11, 8) and ra * rb == L
    inside = squared_lapse(F(8, 5), a, x) / inner
    slow, fast = gamma_squared(F(".55")), gamma_squared(F(".6"))
    assert inside == F(249484, 166375)
    assert max(ra, rb) < slow == F(400, 279) < inside
    # Lower bound t to upper bound the exact maximum, without taking a root.
    assert F(".795") ** 3 < t_cube(u) < F(".796") ** 3
    assert inside < peak(u, F(".795")) < fast == F(25, 16)
    print("Control at 0.55 passes endpoints but fails inside. At 0.6 both pass.")


if __name__ == "__main__":
    certificate()
    control()
