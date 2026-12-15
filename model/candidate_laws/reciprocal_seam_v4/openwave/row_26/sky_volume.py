"""Test a proposed angular and endpoint response against whole fixed-volume balls."""

import json
from math import atanh, cosh, exp, pi, sqrt
from pathlib import Path

import numpy as np
from scipy.interpolate import BSpline, PPoly

from . import signed_marks as signs

OUT = Path(__file__).with_suffix(".json")
X, W = np.polynomial.legendre.leggauss(8)


def records(n, width, shift, double=0):
    """Reconstruct one rank-one contrast matrix using two tap stops per trial."""
    a, g = signs.shape(width, n, shift)
    if double:
        if double not in (-1, 1) or shift or width >= 1 / 32 or n % 32:
            raise ValueError("two opposite placements on an aligned clock")
        a, g = signs.shape(width, n, -1 / 32)
        k, f = signs.shape(width, n, 1 / 32)
        a, g = np.r_[a, k], np.r_[g, double * f]
    stops = np.arange(a[0] - 1, a[-1] + 2)
    if stops[-1] - stops[0] > signs.guide.HORIZON:
        raise ValueError("need a longer lag calibration")
    c, m = signs.launch(a, g, stops, signs.blank())
    # p_ij is the frequency of agreement on independent E,D pairs with a common sign.
    p = (1 + np.outer(m, m)) / 2
    h2 = signs.read(n, c, p)
    i = int(np.argmax(np.diag(h2)))
    if h2[i, i] <= 0:
        raise ValueError("no signed contrast")
    y = h2[i] / sqrt(h2[i, i])
    return stops, c, p, y, float(np.max(abs(h2 - np.outer(y, y))))


class Profile:
    """Spline basis of integral one on the clock grid, zero beyond the pulse."""

    def __init__(self, n, width, shift=0, *, degree=3, double=0):
        if degree not in (3, 5):
            raise ValueError("cubic or quintic basis")
        stops, c, p, y, err = records(n, width, shift, double)
        self.pilot = dict(
            n=n,
            width=width,
            shift=shift,
            degree=degree,
            double=double,
            blank=c,
            stops=[int(stops[0]), int(stops[-1])],
            contrast_error=err,
            agreements=[float(p.min()), float(p.max())],
        )
        pad = (3 * degree + 1) // 2
        knots = signs.ORIGIN + np.arange(stops[0] - pad, stops[-1] + pad + 1) / n
        self.curve = BSpline(knots, np.pad(y, degree), degree, extrapolate=False)
        self.partition = knots[degree:-degree]
        self.lo, self.hi = self.partition[[0, -1]]
        # Integrate the piecewise polynomials in local knot coordinates.
        pp = PPoly.from_spline(self.curve)
        self.amplitude = pp.antiderivative()
        self.primitive = []
        coeff = pp.c
        square = np.zeros((2 * degree + 1, coeff.shape[1]))
        for i, a in enumerate(coeff):
            for j, b in enumerate(coeff):
                square[i + j] += a * b
        for k in range(3):
            self.primitive.append(PPoly(square, knots).antiderivative())
            square = np.pad(square, ((0, 1), (0, 0))) + np.pad(
                square * knots[:-1], ((1, 0), (0, 0))
            )

    def at(self, s):
        return float(self.curve(s)) if self.lo < s < self.hi else 0.0

    def integral(self, a, b, k=0):
        left = max(self.lo, a)
        right = min(self.hi, b)
        if left >= right:
            return 0.0
        primitive = self.primitive[k] if k >= 0 else self.amplitude
        return float(primitive(right) - primitive(left))

    def radial(self, epoch, chi):
        """P, outward component V, radial endpoint C and coherent power U."""
        r = np.tanh(chi)
        m = epoch * cosh(chi)
        lo, hi = epoch * exp(-chi), epoch * exp(chi)
        hp, hm = self.at(hi), self.at(lo)
        p = pi * m * self.integral(lo, hi) / r
        v = (r * p - pi * self.integral(lo, hi, 1)) / r**2
        c = pi * m**2 * ((1 + r) * hp**2 + (1 - r) * hm**2)
        u = pi / 2 * (self.integral(lo, hi, -1) / r) ** 2
        return p, v, c, u


def ball(profile, m0, R):
    """Integrate the induced spatial trace and subtract the change of the endpoint."""
    edge = atanh(R)
    y = cosh(edge)
    s0, s1 = m0 * exp(-edge), m0 * exp(edge)
    P, _, C, U = profile.radial(m0, edge)
    cuts = np.abs(np.log(profile.partition / m0))
    knots = np.unique(np.clip(np.r_[cuts, 0, edge], 0, edge))
    terms = np.zeros(4)
    for a, b in zip(knots[:-1], knots[1:], strict=True):
        for x, weight in zip(X, W, strict=True):
            chi = a + (b - a) * (1 + x) / 2
            r = np.tanh(chi)
            p, v, c, u = profile.radial(m0, chi)
            # δ volume / (4π b) at a fixed coordinate endpoint.
            terms += (
                weight
                * (b - a)
                / 2
                * r
                * r
                * cosh(chi)
                * np.array([3 * p - r * v, c, u, r * r * (c - u)])
            )
    raw, endpoint, coherent, extra = terms
    raw -= R**3 * y * P
    polar = raw + endpoint - R**3 * y * C / 3
    both = raw + endpoint - R**3 * y * U / 3
    # Independent central-clock aperture.
    moment = [profile.integral(s0, s1, i) for i in range(3)]
    cap = pi * (moment[1] * y - (moment[2] + m0 * m0 * moment[0]) / (2 * m0))
    wald = R**3 * y * U / 3
    return dict(
        m0=m0,
        radius=R,
        raw=raw,
        polar=polar,
        both=both,
        corrected_target=cap - wald,
        cap=cap,
        wald=wald,
        area_weight=R**3 * y,
        endpoint=C,
        coherent=U,
        integrals=[endpoint, coherent],
        regularity_control=raw + endpoint - extra - R**3 * y * U / 3,
    )


def pair_control(direction):
    p = Profile(960, 1 / 80, degree=5, double=direction)
    m0 = sqrt((0.5 - 1 / 32) * (0.5 + 1 / 32))
    return dict(
        **p.pilot,
        energy=pi * p.integral(0, 1, 1),
        middle=ball(p, m0, 1 / 16),
        enclosing=ball(p, m0, 0.25),
    )


def report():
    data = []
    for n, width, t in (
        (960, 1 / 80, 0),
        (960, 1 / 160, 0),
        (960, 1 / 80, -1 / 32),
        (960, 1 / 80, 1 / 32),
        (2560, 1 / 80, 0),
    ):
        p = Profile(n, width, t)
        epochs = (0.496, 0.5, 0.504) if not t else (0.5,)
        rows = [
            ball(p, m0, r)
            for m0 in epochs
            for r in (1 / 128, 1 / 64, 1 / 32, 0.25, 0.375, 0.5)
        ]
        data.append(
            dict(
                **p.pilot,
                mean=p.integral(0, 1, -1),
                energy=pi * p.integral(0, 1, 1),
                balls=rows,
            )
        )
    return dict(
        scope="Direct signed comparisons with cubic smoothing. Conditional metric responses in units of 4 pi b.",
        trials=data,
        pair=[pair_control(d) for d in (1, -1)],
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
