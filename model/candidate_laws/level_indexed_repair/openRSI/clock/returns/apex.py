"""Normal departures and returns timed on observer 19's clock."""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def check():
    sky = HERE.parents[2] / "experiments/tidal_shape/registration/sky"
    static = run_path(str(sky / "normal.py"))
    static["survey"]()
    static["source"]()
    # Gamma, speed and proper launch momentum divided by rest mass.
    energy, speed, momentum = Q(901, 899), Q(60, 901), Q(60, 899)
    assert energy**2 * (1-speed**2) == 1
    assert energy*speed == momentum and energy**2-momentum**2 == 1
    assert energy+momentum == Q(31, 29)
    # log(x) between (x-1)/x and x-1, x >= 1.
    low, high = (energy-1)/energy, energy-1
    rapidity_high = energy+momentum-1
    r, s, integral, limit = Q(0), Q(1, 10), Q(1, 20), Q(1, 5)
    rate = integral**2 / (s-r)
    assert rate == Q(1, 40)
    radius = s+high/rate
    assert radius < limit and s+high/(rate/4) > limit
    upper = 2*radius*rapidity_high/low
    assert upper == Q(1530799, 130355)
    assert upper+Q(1, 4) < 12
    # Uniform source bound from the k=1 example. arccos(1/E) < 1/10.
    b = Q(14, 15)
    assert 1-Q(1, 200)+Q(1, 240000) < 1/energy
    assert Q(1, 10)/b < limit
    assert Q(22, 7)/b < Q(7, 2)
    # The independently predicted clock ratio from the two oblique rays.
    for lapse, area in ((Q(1), Q(1)), (Q(1), Q(9, 11)), (Q(11, 10), Q(9, 10)), (Q(6, 5), Q(1))):
        v = Q(4, 5)
        light = (area/lapse)**2
        slow = area**2*(1+(lapse**-2-1)/v**2)
        assert slow > 0
        assert 1+(1-slow/light)/(v**-2-1) == lapse**2
        assert light*lapse**2 == area**2
    # Same light angles. Different clock ratios. A massive test separates them.
    assert (Q(9, 10)/Q(11, 10))**2 == (Q(9, 11)/1)**2
    assert Q(11, 10)**2 != 1
    print("Signed field bound: return before", upper, "plus detection delay.")
    print("Uniform bound: return before 7/2. Two-speed controls passed.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
