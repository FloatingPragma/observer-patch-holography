"""Bounds from two bit frequencies. No eigenvectors, times, positions or mass inputs."""

from dataclasses import dataclass
from math import comb, pi, sqrt

from ..conversion import oscillation, root, times
from ..reader import Band, envelope


@dataclass(frozen=True)
class Reading:
    exposure: Band
    coupling: Band
    clock_spread: Band
    parity_spread: Band


def spread(rates, error):
    """A single sinusoid requires zero. Positive mixtures have nonnegative spread."""
    p, q, r = (Band(max(0, v - error), min(1, v + error)) for v in rates[:3])
    diff = q - p
    squares = envelope(v*v for v in diff)
    if diff.low <= 0 <= diff.high:
        squares = Band(0, squares.high)
    return times(p, r) - squares


def moment(rates, n, error):
    """sin(x)^(2n) as a linear combination of sin(j*x)^2."""
    coefficients = [(-1)**(j+1) * comb(2*n, n-j) / 4**(n-1) for j in range(1, n+1)]
    value = sum(c * p for c, p in zip(coefficients, rates[:n], strict=True))
    radius = sum(map(abs, coefficients)) * error
    if value + radius < 0:
        raise ValueError("Negative spectral moment")
    return Band(max(0, value - radius), min(1, value + radius))


def infer(counts, error=0.0):
    """Coupling in conversion units under the bounded frequency hypothesis."""
    a, b = counts.clock, counts.parity
    if not (3 <= len(a) == len(b) <= 64 and 0 <= error < 1 and
            all(0 <= v <= 1 for v in a + b)):
        raise ValueError("Invalid click records")
    error += 1e-12
    first, second = spread(a, error), spread(b, error)
    if not first.low <= 0 <= first.high or second.high < 0:
        raise ValueError("Clock or parity spectrum inconsistent")
    # The reference promises that the third reading is on its first rising arc.
    # The longer baseline resolves the contrast better on short releases.
    stride = 3 if len(a) >= 6 else 1
    strength, phase = oscillation(a[stride - 1], a[2 * stride - 1], 1, error)
    exposure = times(root(strength), phase).scale(1 / stride)

    power = second_moment(b, error)
    coupling = Band(sqrt(power.low) / exposure.high, sqrt(power.high) / exposure.low)
    return Reading(exposure, coupling, first, second)


def second_moment(b, error):
    """Total squared angle per step, projected transverse to the selected axis."""
    # Sum the positive series for arcsin(sqrt(x))^2. The remaining moments
    # are bounded by the last measured moment on 0 <= x <= 1.
    total, tail, previous = Band(0, 0), pi*pi / 4, 1.0
    for n in range(1, len(b) + 1):
        m = moment(b, n, error)
        if m.low > previous:
            raise ValueError("Increasing spectral moments")
        previous = min(previous, m.high)
        c = 4**n / (2 * n*n * comb(2*n, n))
        total += Band(m.low, previous).scale(c)
        tail -= c
    return Band(total.low, total.high + tail * previous)
