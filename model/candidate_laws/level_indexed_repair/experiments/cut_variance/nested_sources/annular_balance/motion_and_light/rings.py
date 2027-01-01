"""Spatial turn versus area, volume and the independent band reader. Analytic controls."""
from fractions import Fraction as F
from itertools import pairwise
from pathlib import Path
from runpy import run_path

C = run_path(str(Path(__file__).with_name("chords.py")))
integral = C["power"]


def contrast(radii, exponent):
    # Input h(x) = x^exponent in turns. Return the contrast and its angular error factor.
    w, _ = C["weights"](radii)
    return sum(2*t*integral(a, b, exponent+2)/(b*b-a*a)
               for t, (a, b) in zip(w, pairwise(radii)))


def check():
    for markers in ((1, 2, 3, 4, 5), (F(1, 3), 1, F(7, 5), F(11, 4), 5)):
        for i in (0, 1):
            x = tuple(map(F, markers[i:i+4]))
            w, coeff = C["weights"](x)
            for n in (-3, 0, 2):
                # Spatial potential gradient gives h=x^2 f. Central term on bands only.
                q = contrast(x, n+2)
                assert q == C["measures"](x, n)
                scale = F(7, 3)
                assert contrast(tuple(scale*a for a in x), n+2) == q*scale**(n+3)
            # q_radial=x^m plus an arbitrary relabelling u=t*x^k.
            for m in (2, 4, 5):
                expected = contrast(x, m)
                for k, t in ((1, 0), (2, -5), (7, F(1, 3))):
                    observed = 0
                    for radius, c in zip(x, coeff):
                        area = 2*t*radius**(k+1)  # delta A/(4 pi)
                        volume = ((2+k)*t*integral(F(0), radius, k+1)
                                  + integral(F(0), radius, m+2))  # delta V/(4 pi)
                        observed += c*(2*volume/radius-area)
                    assert expected == observed
                # Flat metric times (1+epsilon*x^m)^2. The optical turn vanishes.
                # u=x^(m+1), q=x^m, d(log N)/dx=m*x^(m-1) at first order.
                for r in x:
                    spatial = r**m - (m+1)*r**m
                    assert spatial != 0 and spatial + r*m*r**(m-1) == 0
            # Apply weighted midpoint rule to h=x^2 and h=x^4.
            for m in (2, 4):
                reading = bound = F(0)
                for weight, (a, b) in zip(w, pairwise(x)):
                    factor = 2*weight*integral(a, b, 2)/(b*b-a*a)
                    reading += factor*((a+b)/2)**m
                    bound += abs(factor)*m*b**(m-1)*(b-a)/2
                assert abs(reading-contrast(x, m)) <= bound
    print("Four surveys. Turn, volume, shape and bending agree. Optical and spatial turns separate.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
