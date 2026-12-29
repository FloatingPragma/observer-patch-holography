"""Exact synthetic controls for the differential range measurement in SOURCE_SWAP.md."""

from fractions import Fraction as Q


def launch_curvature(y, radius, mass_b, mass_c, clock_scale, support=0):
    """B and C at (+3,0), (-3,0); rest launch at (0,y). Masses in GM/c² units."""
    assert radius**2 == 9 + y**2
    # Common acceleration from A and the surroundings. Set c=1 in this geometry.
    ax = Q(2, 17) + 3 * (mass_b - mass_c) / radius**3 + support
    ay = -Q(3, 19) - y * (mass_b + mass_c) / radius**3
    range_c = (3 * ax + y * ay) / radius
    range_b = (-3 * ax + y * ay) / radius
    # Local light time scales once, squared local elapsed time scales twice.
    curvature = (range_c - range_b) / clock_scale
    return (clock_scale * radius) * curvature


def contrasts(y, radius, mass_b, mass_c, clocks, extra_ab=0):
    base = launch_curvature(y, radius, 0, 0, clocks[0])
    ab = launch_curvature(y, radius, mass_b, 0, clocks[1], support=extra_ab)
    ac = launch_curvature(y, radius, 0, mass_c, clocks[2])
    return ab - base, base - ac


def check():
    far = (Q(4), Q(5))
    near = (Q(9, 4), Q(15, 4))
    clocks = (Q(7, 3), Q(2, 5), Q(13))
    other_clocks = (Q(11), Q(3, 8), Q(5, 7))
    for mass_b, mass_c in [(Q(2, 1000), Q(5, 1000)), (Q(1, 1000), Q(1, 1000))]:
        f = contrasts(*far, mass_b, mass_c, clocks)
        n = contrasts(*near, mass_b, mass_c, other_clocks)
        assert f == contrasts(*far, mass_b, mass_c, other_clocks)
        for terms in (f, n):
            assert min(terms) > 0 and terms[0] / terms[1] == mass_b / mass_c
        expected = ((3 / far[1]) / (3 / near[1])) ** 3
        assert expected == Q(27, 64) and sum(f) == expected * sum(n)
        disturbed = contrasts(*far, mass_b, mass_c, clocks, extra_ab=Q(1, 1000))
        assert disturbed[0] / disturbed[1] != mass_b / mass_c
        assert sum(disturbed) != expected * sum(n)
    print("Separate clock units recover the two active mass ratios 2/5 and 1.")
    print("Held far/near curvature = 27/64. A source-dependent support kick fails both tests.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
