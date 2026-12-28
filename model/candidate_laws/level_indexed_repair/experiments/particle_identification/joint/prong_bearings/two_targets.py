"""Can two angular standards determine the incident mass without a known aspect ratio?"""

from fractions import Fraction as Q
from pathlib import Path
from runpy import run_path


kin = run_path(str(Path(__file__).with_name("bearings.py")))
SHARES = [Q(2, 5), Q(2, 3), Q(8, 15), Q(1, 4)]


def observe(energy, probe_mass, target_mass, scale):
    """Construct an independent set of unlabeled synthetic directions for one target."""
    p2 = energy**2 - probe_mass**2
    assert p2 > 0 and target_mass > 0 and scale > 0
    total = energy + target_mass
    raw_h = scale * 2 * target_mass / total
    raw_f = scale * (1 - p2 / total**2)
    panel = []
    for i, t in enumerate(SHARES):
        y2 = t * (raw_h - raw_f * t)
        assert y2 > 0
        panel.append((t if i % 2 else 1 - t, y2))
    (result,) = kin["recover"](panel, calibrated=False)
    return result


def shape(curve):
    h, f = curve
    return (f - h) / h**2


def massless_standard(left, right):
    h1, h2 = left[0], right[0]
    w = shape(left)
    assert h1 != h2 and w == shape(right) and w < 0
    scale = -1 / (4 * w)
    energy_ratios = [(2 * scale - h) / h for h in (h1, h2)]
    assert min(energy_ratios) > 0
    return scale, energy_ratios


def three_target_standard(panels):
    """Interpolate w in inverse raw longitudinal coefficient."""
    (x, u), (y, v), (z, w) = sorted((1 / p[0], shape(p)) for p in panels)
    assert x < y < z
    slope_xy, slope_yz = (v - u) / (y - x), (w - v) / (z - y)
    a = (slope_yz - slope_xy) / (z - x)
    b = slope_xy - a * (x + y)
    constant = u - a * x**2 - b * x
    if a == b == 0:
        assert constant < 0
        return Q(0), -1 / (4 * constant)
    assert -1 < b < 0 and a > 0 and 4 * a * constant == b * (b + 1)
    return -b, a / -b


def main():
    energy = Q(3)
    scale = Q(5, 4)
    panels = [observe(energy, Q(0), mass, scale) for mass in (Q(1), Q(3))]
    assert panels == [(Q(5, 8), Q(35, 64)), (Q(5, 4), Q(15, 16))]
    assert all(kin["mass_ratios"](*curve)[1] == Q(1, 5) for curve in panels)
    assert massless_standard(*panels) == (scale, [3, 1])

    for incident in (Q(0), Q(1, 4), Q(1), Q(3, 2)):
        (h1, f1), (h2, f2) = (observe(energy, incident, m, scale) for m in (Q(1), Q(3)))
        diff = shape((h1, f1)) - shape((h2, f2))
        delta = 1 / h1 - 1 / h2
        z = (incident / energy) ** 2
        assert diff == z * delta * (scale * (1 / h1 + 1 / h2) - 1)
        assert 0 <= z * h2 * delta**2 <= 2 * diff
        assert (diff == 0) == (incident == 0)

    for mass in (Q(0), Q(1), Q(2)):
        standards = [observe(energy, mass, m, scale) for m in (Q(1), Q(2), Q(3))]
        assert three_target_standard(standards) == ((mass / energy) ** 2, scale)

    # A changing aspect ratio can counterfeit the same null with a massive projectile.
    unequal = [observe(Q(2), Q(1), m, 1 - 1 / m**2) for m in (Q(2), Q(3))]
    assert unequal[0][0] != unequal[1][0]
    assert shape(unequal[0]) == shape(unequal[1]) == Q(-1, 4)
    assert massless_standard(*unequal)[0] == 1
    print(
        "One common transverse scale recovered:",
        scale,
        "incident energy/target masses:",
        3,
        1,
    )
    print(
        "Each panel on an uncorrected scale permits a squared projectile/target ratio of 1/5."
    )
    print(
        "Massive controls pass the finite-error bound. Target-dependent scales counterfeit the null."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
