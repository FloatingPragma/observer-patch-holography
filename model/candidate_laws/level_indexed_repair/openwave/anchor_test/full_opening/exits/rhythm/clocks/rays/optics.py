"""Check the inverse optical calculation in squared interval ratios and Z."""

from fractions import Fraction as Q

SLOPES = (Q(1, 3), Q(16, 65))
SUPPLIES = (Q(0), Q(1, 6), Q(3, 16), Q(2, 5))


def recover(trains):
    """Each station supplies (T squared, S/T cubed)."""
    (t, z), (v, w) = trains
    if min(t, z, v, w) <= 0 or z == 1 or 65 * w != 17 + 48 * z:
        return None
    chi = 1 / (3 * (1 - z))
    if any(1 + chi * s <= 0 for s in SUPPLIES):
        return None
    x, y = 1 / (t * z), 1 / (v * w)
    if len({x, y, Q(1)}) != 3:
        return None
    a, b = (t * x - 1) / (x - 1), 1 + x + x * x
    c, d = (v * y - 1) / (y - 1), 1 + y + y * y
    det = a * d - b * c
    if not det:
        return None
    u, lam = (d - b) / det, (a - c) / det
    if u <= 0:
        return None
    out = {}
    for s in SUPPLIES:
        mass = 1 - lam - u / (1 + chi * s)
        if mass < 0:
            return None
        # Nonnegative mass makes F squared monotone for lam < 0 or
        # concave for lam >= 0, so positivity at both ends suffices.
        f = 1 - lam - mass
        assert f == u / (1 + chi * s) > 0
        for r, slope, (ratio, _) in zip((x, y), SLOPES, trains, strict=True):
            lapse = 1 - mass / r - lam * r * r
            assert lapse == f * ratio * (1 + slope * s) > 0
        out[s] = mass / 2 - lam
    return chi, u, lam, out


def check():
    first = ((Q(1), Q(2, 3)), (Q(1), Q(49, 65)))
    other = ((Q(1), Q(5, 6)), (Q(1), Q(57, 65)))
    for trains, chi, change in [(first, 1, Q(1, 7)), (other, 2, Q(2, 9))]:
        c, u, lam, fall = recover(trains)
        assert (c, u, lam, fall[0]) == (chi, 1, 0, 0)
        assert fall[Q(2, 5)] == change
    assert recover((first[0], other[1])) is None
    assert recover(((Q(1), Q(1)), (Q(2), Q(1)))) is None
    # Even when Z agrees, changing T can give an inadmissible reconstruction.
    assert recover(((Q(3, 2), Q(2, 3)), first[1])) is None
    assert recover(((Q(6, 5), Q(2, 3)), (Q(130, 119), Q(49, 65)))) is None
    for chi in (Q(-1, 2), Q(-1), Q(1), Q(2), Q(3)):
        u = Q(1, 2)
        ratios = [1 - slope / chi for slope in SLOPES]
        radii = [1 - u + u / z for z in ratios]
        trains = [(1 / (x * z), z) for x, z in zip(radii, ratios, strict=True)]
        c, v, lam, fall = recover(trains)
        assert (c, v, lam) == (chi, u, 0)
        assert (fall[Q(2, 5)] - fall[0]) * chi > 0
    for y, expected_lam in [(Q(7, 6), Q(-36, 365)), (Q(29, 25), Q(5000, 94253))]:
        trains = ((Q(6, 5), Q(2, 3)), (65 / (49 * y), Q(49, 65)))
        c, u, lam, fall = recover(trains)
        assert c == 1 and lam == expected_lam
        assert fall[Q(2, 5)] == (1 - 3 * lam - u * Q(5, 7)) / 2
    print(
        "Checked both signs of mass change and lambda, two distinct forecasts and rejected controls"
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions")
    check()
