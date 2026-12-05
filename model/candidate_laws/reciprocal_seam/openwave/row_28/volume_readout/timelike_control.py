"""Exact algebraic and interval controls for the timelike clock triangle."""

from fractions import Fraction as F
from math import acosh, log, sqrt


def sinh_bounds(x):
    """Enclose sinh(x) for x >= 0 with rational series and tail bounds."""
    term = total = x
    for j in range(1, 20):
        term *= x**2 / (2*j * (2*j + 1))
        total += term
    rho = x**2 / (40 * 41)
    assert 0 <= rho < 1
    return total, total + term * rho / (1-rho)


def gamma_bounds(x, beta, r):
    assert x > 0 and 0 < r < beta-1
    a = (beta-1-r)/2
    b = (beta-1+r)/2
    alo, ahi = sinh_bounds(a*x)
    blo, bhi = sinh_bounds(b*x)
    xlo, xhi = sinh_bounds(x)
    ylo, yhi = sinh_bounds(beta*x)
    return 1 + 2*alo*blo/(xhi*yhi), 1 + 2*ahi*bhi/(xlo*ylo)


def verify():
    gamma = F(35, 27)
    # At x = log(2), cosh(x), sinh(x), cosh(3*x), sinh(3*x).
    cx, sx, c3x, s3x = F(5, 4), F(3, 4), F(65, 16), F(63, 16)
    assert cx*c3x - gamma*sx*s3x == cx
    # At x/2, the products cosh(x/2)cosh(3*x/2) and sinh(x/2)sinh(3*x/2).
    held = F(27, 16) - gamma*F(7, 16)
    assert held == F(121, 108)
    flat_r_squared = 1 + 3**2 - 2*3*gamma
    assert flat_r_squared == F(20, 9)

    # For the error box the smallest gamma curve uses beta_lo, r_hi.
    # The largest uses beta_hi, r_lo. Both decrease in x on this box.
    beta_lo, beta_hi = F(299, 100), F(301, 100)
    r_lo, r_hi = F(99, 100), F(101, 100)
    g_lo, g_hi = gamma-F(1, 1000), gamma+F(1, 1000)
    x_lo, x_hi = F(6801, 10000), F(7057, 10000)
    assert 0 < (beta_lo-1-r_hi)/2 <= (beta_hi-1-r_lo)/2 < 1
    assert 0 < (beta_lo-1+r_lo)/2 <= (beta_hi-1+r_hi)/2 < beta_lo
    assert gamma_bounds(x_lo, beta_lo, r_hi)[0] > g_hi
    assert gamma_bounds(x_hi, beta_hi, r_lo)[1] < g_lo
    flat_gamma_min = (1 + beta_lo**2 - r_hi**2) / (2*beta_lo)
    assert flat_gamma_min > g_hi

    return {
        "calibration_x": "log(2)",
        "held_cosh_interval": str(held),
        "held_elapsed_ratio": acosh(held)/(log(2)/2),
        "flat_elapsed_ratio": sqrt(flat_r_squared),
        "enclosure_x": [str(x_lo), str(x_hi)],
        "flat_minimum_lorentz_factor": str(flat_gamma_min),
    }


if __name__ == "__main__":
    from json import dumps

    print(dumps(verify(), indent=2, sort_keys=True))
