"""What three local frequency and bearing comparisons would imply for the timed interval."""

from fractions import Fraction as F
from itertools import product
from pathlib import Path
from runpy import run_path
import sys

T = run_path(str(Path(__file__).with_name("trains.py")))


def bands(counts, delay=F(2)):
    """Each normalized phase advance lies strictly inside its interval."""
    return tuple(((n-1)/rate-delay, (n+1)/rate+delay)
                 for n, rate in zip(counts, T["RATES"][197].values(), strict=True))


def chord(gram, phase):
    """Greatest signed squared norm of a displacement at three fixed projections."""
    a, b, c = gram  # 01, 12, 20
    i, j, k = phase
    return 2*i*j/a-a*(k-(b*i+c*j)/a)**2/(2*b*c)


def ceiling(gram, bounds):
    """Supremum over three open phase bands. Requires distinct future null directions."""
    assert len(gram) == len(bounds) == 3 and min(gram) > 0
    assert all(0 < lo < hi for lo, hi in bounds)
    candidates = list(product(*bounds))
    for i in range(3):
        j, k = (i+1) % 3, (i+2) % 3
        for x, y in product(bounds[i], bounds[j]):
            z = (gram[j]*x+gram[k]*y)/gram[i]
            if bounds[k][0] <= z <= bounds[k][1]:
                point = [None]*3
                point[i], point[j], point[k] = x, y, z
                candidates.append(tuple(point))
    return max(chord(gram, point) for point in candidates)


def check():
    # The first seven windows have a bracketing pulse on each side on all channels.
    readings = T["check"]()
    bracketing = {(counts, total) for counts, total, _, ok in readings if ok}
    assert len(bracketing) == 1
    (counts, total), = bracketing
    bounds = bands(counts)
    required = F(total*168, 433)**2
    # These directions and calibration frequencies are comparison instruments.
    planar = (F(3, 2),)*3
    lifted = (F(3, 2)*(1-F(1, 16)**2),)*3
    for i in range(3):
        assert 2*bounds[i][1]*bounds[(i+1) % 3][1]/planar[i] > required
    flat, tilt = ceiling(planar, bounds), ceiling(lifted, bounds)
    assert flat < required < tilt
    assert chord(lifted, [hi-F(1, 10) for _, hi in bounds]) > required
    return flat, required, tilt


if __name__ == "__main__":
    if not __debug__:
        sys.exit("Enable assertions.")
    print(check())
