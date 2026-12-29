"""Check the dimensionless shell controls and a held pair of native timing books."""

from contextlib import redirect_stdout
from fractions import Fraction as F
from io import StringIO
from math import isqrt
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def sqrt_bounds(value):
    """Enclose a rational square root, rounding outwards at 10^-8."""
    precision = 10**8
    n = isqrt(value.numerator * precision**2 // value.denominator)
    low = F(n, precision)
    high = low if low * low == value else F(n + 1, precision)
    assert low * low <= value <= high * high
    return low, high


def radial_survey(x, k, cells=1024):
    """Bound ℓ/(r₂−r₁) by endpoint rectangles in fractional shell position."""
    assert 0 <= x < 1 < k
    total_low = total_high = F(0)
    for i in range(cells + 1):
        u = 1 + (k - 1) * F(i, cells)
        low, high = sqrt_bounds(u / (u - x))
        if i:
            total_low += low
        if i < cells:
            total_high += high
    return total_low / cells, total_high / cells


def rate_squared(x, k):
    return (1 - x / k) / (1 - x)


def controlled_geometry():
    # Instrument reports. All intervals permit independent worst-case errors.
    k_low, k_high = F(199, 100), F(201, 100)
    beta_low, beta_high = F(1141, 1000), F(1143, 1000)
    x_low, x_high = F(33, 100), F(169, 500)
    # The integral increases with x and decreases with k.
    assert radial_survey(x_low, k_low)[1] < beta_low
    assert radial_survey(x_high, k_high)[0] > beta_high
    # Positive control with independently specified spatial input.
    actual = radial_survey(F(1, 3), F(2))
    assert beta_low < actual[0] <= actual[1] < beta_high
    q2 = rate_squared(F(1, 3), F(2))
    assert q2 == F(5, 4)
    # The clock forecast is increasing in both k and x on the positive branch.
    q_lo = sqrt_bounds(rate_squared(x_low, k_low))[0]
    q_hi = sqrt_bounds(rate_squared(x_high, k_high))[1]
    assert (
        F(11158, 10000)
        < q_lo
        <= sqrt_bounds(q2)[0]
        < sqrt_bounds(q2)[1]
        <= q_hi
        < F(11210, 10000)
    )
    assert radial_survey(F(0), F(2)) == (1, 1)
    assert F(1001, 1000) < q_lo  # Upper edge of the constant-lapse control.
    fall_lo, fall_hi = sqrt_bounds(k_low**3)[0], sqrt_bounds(k_high**3)[1]
    assert (
        F(2807, 1000)
        < fall_lo
        < sqrt_bounds(F(8))[0]
        < sqrt_bounds(F(8))[1]
        < fall_hi
        < F(2850, 1000)
    )
    print("Control | compactness", x_low, x_high)
    print("Control | proper-clock ratio", float(q_lo), float(q_hi))
    print("Control | finite fall-time ratio", float(fall_lo), float(fall_hi))


def native_spokes():
    # The existing verifier decodes the original payments, re-matches the dated
    # tickets to the pre-intervention train, and reads the funded return spans.
    verifier = HERE.parents[1] / "source_triangle/train_calibration/check.py"
    with redirect_stdout(StringIO()):
        row = run_path(str(verifier))["check"]()["1501"]["7"]
    first, last = row["witness43to66"]
    assert (first[0], first[2], first[4]) == (653, 1954, 1949)
    assert (last[0], last[2], last[4]) == (657, 1966, 1961)
    relative_66 = F(last[2] - first[2] - 1, last[4] - first[4] + 1)
    relative_95 = F(row["preGateRate95"][0])
    assert relative_95 == relative_66 == F(11, 13)
    constant, coef95, coef66 = row["fundedSpokeCoefficients"]
    assert (constant, coef95, coef66) == (2, -2, -2)
    max_residual = constant + coef95 * relative_95 + coef66 * relative_66
    assert max_residual == -F(18, 13)
    print("Held native spoke | absolute composition residual at least", -max_residual)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required")
    controlled_geometry()
    native_spokes()
