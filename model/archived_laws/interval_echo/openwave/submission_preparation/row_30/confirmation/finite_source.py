"""Evaluate the finite source with verified scalar roots and signed read errors."""

from dataclasses import dataclass
from fractions import Fraction
from math import atan2, cos, factorial, pi, sin

import mpmath as math
import numpy as np
from scipy.optimize import brentq

from . import terms

math.mp.dps = 85
math.iv.dps = 75
mp, iv = math.mp, math.iv


def rational(value, context):
    number = Fraction(value)
    return context.mpf(number.numerator) / number.denominator


def center(interval, tolerance):
    value = float(interval.mid)
    assert float(abs(interval - iv.mpf(value)).b) <= tolerance
    return value


def enclosure(left, right):
    return iv.mpf([iv.mpf(left).a, iv.mpf(right).b])


def endpoint_angles(a, b, context):
    ta, tb = context.tan(a / 2), context.tan(b / 2)
    return tb / ta, -ta * tb


def end_shift(q, eta, context, critical=False):
    if critical:
        return (context.pi + q) / 2
    return context.atan2(context.sin(q), context.cos(q) - eta)


def phase_law(a, b, q):
    z = iv.sin((a - b) / 2) ** 2 + iv.sin(a) * iv.sin(b) * iv.sin(q / 2) ** 2
    return 2 * iv.atan2(iv.sqrt(z), iv.sqrt(1 - z))


@dataclass(frozen=True)
class Mode:
    phase: object
    q: object


class Spectrum:
    def __init__(self, n, a, b):
        assert 0 < b <= a <= Fraction(1, 8)
        self.n = n
        self.critical = a == b
        self.a, self.b = (rational(x, iv) for x in (a, b))
        self.eta = endpoint_angles(self.a, self.b, iv)
        self.aps = endpoint_angles(*(rational(x, mp) for x in (a, b)), mp)
        self.approx = tuple(map(float, self.aps))
        self.modes = tuple(self.mode(rank) for rank in range(1, n + 1))
        self.low = np.array([float(item.phase.a) for item in self.modes]) - 2e-16
        self.high = np.array([float(item.phase.b) for item in self.modes]) + 2e-16
        self.nominal = np.array([center(item.phase, 2**-55) for item in self.modes])
        sine, cosine = iv.sin(self.a), iv.cos(self.a)
        plus = np.array(
            [
                [center(x / 2, 2e-15) for x in row]
                for row in ((1 + cosine, -sine), (-sine, 1 - cosine))
            ]
        )
        self.end_projector = plus

    def mode(self, rank):
        def floating(q):
            ell = (
                (pi + q) / 2
                if self.critical
                else atan2(sin(q), cos(q) - self.approx[0])
            )
            right = atan2(sin(q), cos(q) - self.approx[1])
            return (self.n - 1) * q + ell + right - rank * pi

        root = mp.mpf(brentq(floating, 0, pi, xtol=2e-15))
        for _ in range(4):
            sn, cs = mp.sin(root), mp.cos(root)
            residual = (self.n - 1) * root - rank * mp.pi
            derivative = mp.mpf(self.n - 1)
            for i, eta in enumerate(self.aps):
                if not i and self.critical:
                    residual += (mp.pi + root) / 2
                    derivative += mp.mpf(0.5)
                else:
                    residual += mp.atan2(sn, cs - eta)
                    derivative += (1 - eta * cs) / (1 - 2 * eta * cs + eta**2)
            root -= residual / derivative

        radius = mp.mpf(2) ** -100
        lo, hi = (iv.mpf(str(root + delta)) for delta in (-radius, radius))

        def residual(q):
            left = end_shift(q, self.eta[0], iv, self.critical)
            right = end_shift(q, self.eta[1], iv)
            return (self.n - 1) * q + left + right - rank * iv.pi

        assert 0 < lo and hi < iv.pi
        assert residual(lo).b < 0 < residual(hi).a
        q = enclosure(lo, hi)
        return Mode(phase_law(self.a, self.b, q), q)

    def isolate(self, tag):
        h = float(terms.TAG_HALF_WIDTH)
        inside = np.flatnonzero((self.low >= tag - h) & (self.high <= tag + h))
        if len(inside) != 1:
            return None
        target = int(inside[0])
        separated = (self.high < tag - 2 * h) | (self.low > tag + 2 * h)
        return target if int(np.count_nonzero(separated)) == self.n - 1 else None

    def projector(self, target, columns):
        q = self.modes[target].q
        angle = end_shift(q, self.eta[0], iv, self.critical)
        profile = [iv.sin(i * q + angle) for i in range(self.n)]
        norm = iv.sqrt(sum(x**2 for x in profile))
        u = np.array([center(x / norm, 2e-15) for x in profile])
        mirror = u[::-1]
        plus = self.end_projector
        minus = np.eye(2) - plus
        launch = columns // 2
        receiver_gauge = np.repeat(np.where(np.arange(self.n) % 2 == 0, 1, -1), 2)
        p = (
            np.outer(u, u[launch]).repeat(2, axis=0)
            * plus[np.arange(2 * self.n) % 2, :][:, columns % 2]
            + np.outer(mirror, mirror[launch]).repeat(2, axis=0)
            * minus[np.arange(2 * self.n) % 2, :][:, columns % 2]
        )
        return p * receiver_gauge[:, None] * receiver_gauge[columns]


def grid_centers(tag):
    unit = 2 * rational(terms.TAG_HALF_WIDTH, iv) / (terms.GRID - 1)
    return [
        iv.mpf(float(tag)) + (i - terms.GRID // 2) * unit for i in range(terms.GRID)
    ]


def sinc(x):
    if x.a <= 0 <= x.b:
        radius = abs(x).b
        assert radius < 1
        return enclosure((1 - radius**2 / 6).a, iv.mpf(1))
    return iv.sin(x) / x


def envelope(x):
    return (sinc(terms.TIMER * x / 2) / sinc(x / 2)) ** 2


def filtered_weight(phase, center_tag):
    return ((envelope(phase - center_tag) + envelope(phase + center_tag)) / 2) ** 2


def off_line_allowance():
    # Worst offset of any unselected positive/negative phase after recentering.
    h = rational(terms.TAG_HALF_WIDTH, iv)
    tail = (terms.TIMER * iv.sin(h / 2)) ** -4
    bound = float(tail.b) + 1e-20
    assert bound + 2**-40 < terms.SIGNED_SOURCE_ERROR
    return bound


def reduced_cosine(angle):
    """Polynomial cosine on a bounded argument after periodic and mirror reduction."""
    two_pi = float(2 * mp.pi)
    angle = abs(angle - np.rint(angle / two_pi) * two_pi)
    positive = angle <= pi / 2
    reduced = np.where(positive, angle, pi - angle)
    assert np.max(abs(reduced)) < 1.571
    square = reduced**2
    value = 0.0
    for j in range(12, -1, -1):
        value = value * square + (-1) ** j / factorial(2 * j)
    return np.where(positive, value, -value)


def scout_means(spectrum):
    theta = spectrum.nominal
    values = np.empty(terms.SCOUT_STEPS)
    for start in range(0, len(values), 1024):
        steps = terms.SCOUT_STEP * np.arange(start, min(start + 1024, len(values)))
        expected = reduced_cosine(steps[:, None] * theta)
        values[start : start + len(steps)] = expected.mean(axis=1)
    # |theta|<1/4, elapsed <2^20 and each rounded reduction contributes
    # <2^-35. The polynomial remainder at |x|<1.571 is <2^-58.
    assert len(theta) <= 600 and np.max(theta) < 0.25
    assert 5 * 2**-35 + 2**-40 < terms.SIGNED_SOURCE_ERROR
    return np.clip(values, -1, 1)
