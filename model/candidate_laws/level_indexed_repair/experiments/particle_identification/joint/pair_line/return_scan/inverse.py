"""Independent rest-mass and energy-zero checks for elastic backward returns."""

from fractions import Fraction as F
from math import isqrt


def returned(energy, projectile, target):
    if not 0 <= projectile < min(energy, target):
        raise ValueError(
            "Backward flight requires target mass and beam energy above projectile mass"
        )
    k = (target**2 + projectile**2) / (2 * target)
    return (energy * k + projectile**2) / (energy + k)


def two_returns(x, z, v, w):
    """One target initially at rest; x goes to z and v goes to w."""
    denominator = (x - z) - (v - w)
    if not (x > v > w > 0 and x > z > w and denominator > 0):
        raise ValueError("Inconsistent ordering or unresolvable loss contrast")
    squared_mass = (v * w * (x - z) - x * z * (v - w)) / denominator
    k = (x * z - v * w) / denominator
    if not 0 <= squared_mass < w**2 or k <= 0 or k**2 <= squared_mass:
        raise ValueError("Inconsistent backward mass shells")
    return squared_mass, k


def affine_scan(inputs, outputs):
    """Recover the zero in a common affine meter from three equally spaced inputs."""
    x, middle, final = inputs
    y, second, third = outputs
    if not final - middle == middle - x > 0:
        raise ValueError("The input spacings must be equal and positive")
    first_rise, second_rise = second - y, third - second
    if not first_rise > second_rise > 0:
        raise ValueError(
            "Three backward returns must resolve a decreasing positive slope"
        )
    t = (final * second_rise - x * first_rise) / (first_rise - second_rise)
    u = ((middle + t) * second - (x + t) * y) / (middle - x)
    zero = (u - t) / 2
    k = (u + t) / 2
    beta = (x + t) * y - u * x
    mass_squared = beta + zero**2
    calibrated = two_returns(final - zero, third - zero, x - zero, y - zero)
    if calibrated != (mass_squared, k):
        raise ValueError("Inconsistent third response")
    return zero, mass_squared, k


def target_mass(squared_mass, k):
    """Exact rational positive root for the rational examples below."""
    gap_squared = k**2 - squared_mass
    gap = F(isqrt(gap_squared.numerator), isqrt(gap_squared.denominator))
    assert gap**2 == gap_squared
    return k + gap


def resolution_example():
    """Conservative bounds for the two B returns, with incident energy normalized to one."""
    error = F(1, 1000)
    # v is measured at B immediately before the second scatter. A guide can do work.
    vl, vh = F(1, 3) - error, F(1, 3) + error
    zl, zh = (F(1, 2) - error) * (1 - error), F(1, 2) + error
    wl, wh = (F(1, 4) - error) * (1 - error), F(1, 4) + error
    assert wh < min(vl, zl) < 1 and zh < 1
    small_loss_gap = 1 - zh - vh + wl
    large_loss_gap = 1 - zl - vl + wh
    assert small_loss_gap > 0
    high_b = ((vl + zl - vl * zl) * wh - vl * zl) / small_loss_gap
    low_k = (zl - vh * wh) / large_loss_gap
    high_k = (zh - vl * wl) / small_loss_gap
    assert 0 < high_b < F(56, 1000) ** 2
    lower_target = F(1971, 1000)
    assert low_k > 0 and low_k**2 - high_b > (lower_target - low_k) ** 2
    assert 2 * high_k < F(2024, 1000)


def check():
    resolution_example()
    x = F(1)
    for projectile in (F(0), F(1, 8), F(1, 3)):
        for a, b in ((F(1), F(2)), (F(2), F(1)), (F(3, 4), F(3, 4))):
            y, z = (returned(x, projectile, m) for m in (a, b))
            w = returned(y, projectile, b)
            assert w == returned(z, projectile, a)
            mass_squared, k = two_returns(x, z, y, w)
            assert (mass_squared, target_mass(mass_squared, k)) == (projectile**2, b)
            assert target_mass(mass_squared, (x * y - mass_squared) / (x - y)) == a
            null = 1 / (1 / y + 1 / z - 1 / x)
            assert (w == null) == (projectile == 0)
            assert w >= null
            # Measured energy loss at the intervening guide is also allowed.
            v = (projectile + y) / 2
            assert two_returns(x, z, v, returned(v, projectile, b)) == (mass_squared, k)

    # Held forecast for the weighed X: same target at 511 and 255.5 keV input.
    anchor = F(511)
    high, low = anchor, anchor / 2
    assert [returned(energy, F(0), anchor) for energy in (high, low)] == [
        anchor / 3, anchor / 4
    ]
    squared, k = two_returns(high, anchor / 3, low, anchor / 4)
    assert (squared, target_mass(squared, k)) == (0, anchor)
    # A massive rival shares the first line. Its second return fixes a
    # physical backward branch (k > projectile mass and outgoing energy > mass).
    rival_mass = anchor / 4
    rival_second = anchor * F(17, 58)
    squared, k = two_returns(high, anchor / 3, low, rival_second)
    assert squared == rival_mass**2 and k == anchor * F(13, 32) > rival_mass
    assert rival_second > rival_mass
    assert two_returns(x, F(1, 2), F(1, 3), F(1, 4)) == (0, 1)
    assert two_returns(x, F(1, 2), F(1, 3), F(17, 58)) == (F(1, 16), F(7, 8))
    for projectile in (F(0), F(1, 3)):
        for target in (F(1), F(5, 4)):
            for gain, zero in ((F(1), F(0)), (F(2), F(7)), (F(3, 5), F(-9))):
                inputs = [F(i) for i in (1, 2, 3)]
                outputs = [returned(e, projectile, target) for e in inputs]
                c, squared, k = affine_scan(
                    [zero + gain * e for e in inputs],
                    [zero + gain * e for e in outputs],
                )
                assert c == zero and squared == (gain * projectile) ** 2
                assert target_mass(squared, k) == gain * target

    # An ordered nonlinear scale reproduces entire sequences of returns.
    def massive_level(n):
        return F(2**n + 1, 2**n - 1)

    for n in range(1, 15):
        for a in (2, 4, 6):
            assert returned(F(1, n), F(0), F(2, a)) == F(1, n + a)
            assert returned(
                massive_level(n), F(1), massive_level(a // 2)
            ) == massive_level(n + a)
    # External terrestrial benchmarks in MeV, used only for the held forecast.
    electron, muon, tau = map(F, ("0.51099895000", "105.6583755", "1776.93"))
    line = muon / 2
    fractions = [returned(line, F(0), mass) / line for mass in (electron, muon, tau)]
    assert fractions[1] == F(1, 2)
    print(
        "Null return benchmark 1/4. With the same two first returns a massive probe gives 17/58."
    )
    print(
        "At a muon half-energy return the electron, muon and tau fractions would be",
        *(f"{float(f):.6f}" for f in fractions),
    )
    print(
        "Three strengths recover an unknown common affine zero; a nonlinear scale can copy all returns."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
