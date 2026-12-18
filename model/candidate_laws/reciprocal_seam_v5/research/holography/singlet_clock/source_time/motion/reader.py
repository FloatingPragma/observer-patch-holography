"""Recover the material probabilities from phase scans, without a clock model."""

from dataclasses import dataclass

import numpy as np
from flint import acb, arb, ctx

GAIN = 8192
LIMIT = 120_000


def allowance(n):
    if n < 1:
        raise ValueError("Invalid trial count")
    return np.sqrt(np.log(2*LIMIT/.005)/(2*n)) + 5e-9


def fringe(p, c):
    a, b = p[..., 0]-p[..., 2], p[..., 1]-p[..., 3]
    return a+1j*(b-c*a)/np.sqrt(1-c*c)


def quadrature(p, c):
    a, b = p[0]-p[2], p[1]-p[3]
    return acb(a, (b-c*a)/(1-c*c).sqrt())


def phase(pair, reference, c):
    short, long = [quadrature(p, c)/reference for p in pair]
    if not abs(abs(short)-1).contains(0) or not abs(abs(long)-1).contains(0):
        raise ValueError("Incompatible phase marks")
    # Use the coarse phase only to select the winding of the longer observation.
    centre = short.mid().arg().mid()
    a = (short*acb(0, -centre).exp()).arg()
    b = (long*acb(0, -GAIN*centre).exp()).arg()
    if not abs(GAIN*a) < arb.pi() or not (GAIN*a).overlaps(b):
        raise ValueError("Unresolved winding")
    return centre+b/GAIN


def angles(calibration, e):
    def enclose(pair):
        return [[arb(float(x), e) for x in p] for p in pair]

    with ctx.workprec(96):
        ref = enclose(calibration[0])[0]
        p, q, r, s = ref
        if 0 in r-q:
            raise ValueError("No reference fringe")
        c = (s-r+q-p)/(2*(r-q))
        if not abs(c) < 1:
            raise ValueError("No reference contrast")
        reference = quadrature(ref, c)
        rows = [phase(enclose(pair), reference, c) for pair in calibration[1:]]
        cosine = rows[0].cos()
        if not cosine.overlaps(c):
            raise ValueError("Inconsistent terminal step")
        nodes = [acb(0, angle).exp() for angle in rows[1:]]
        mid = np.array([complex(x.mid()) for x in nodes])
        error = max(float(abs(x-complex(y)).upper()) for x, y in zip(nodes, mid, strict=True))
        return float(cosine), float(abs(cosine-float(cosine)).upper()), mid, error


@dataclass(frozen=True)
class Result:
    value: np.ndarray
    radius: np.ndarray
    reference: np.ndarray
    error: float

    def window(self, first, last):
        s = slice(first-1, last)
        if not 1 <= first <= last <= len(self.value) or np.any(~np.isfinite(self.radius[s])):
            raise ValueError("No resolved signal throughout the requested window")
        return self.value[s], self.radius[s]


def solve(matrix, data, error):
    """Residual check for the inverse. Each true coefficient has modulus at most one."""
    try:
        inverse = np.linalg.inv(matrix)
    except np.linalg.LinAlgError as exc:
        raise ValueError("Unresolved phase scan") from exc
    norm = np.linalg.norm(inverse, np.inf)
    residual = np.linalg.norm(inverse @ matrix-np.eye(len(matrix)), np.inf)
    if not (norm < 3 and residual < 1e-10):
        raise ValueError("Unresolved phase scan")
    solved = inverse @ data
    bound = norm*error+residual+1e-9
    ref = solved[:, 0]
    good = abs(ref) > bound
    value = np.zeros_like(solved[:, 1:].real)
    radius = np.full_like(value, np.inf)
    ratio = solved[good, 1:]/ref[good, None]
    upper = np.minimum(1., (abs(solved[good, 1:])+bound)/(abs(ref[good, None])-bound))
    width = (1+upper)*bound/abs(ref[good, None])+1e-11
    if np.any((abs(ratio.imag) > width) | (ratio.real < -width) | (ratio.real > 1+width)):
        raise ValueError("Incompatible material and clock signals")
    value[good] = ratio.real
    radius[good] = width
    return Result(value, radius, ref, bound)


def resolve(calibration, reference, joint, n, *, resolution=None):
    e = allowance(resolution or n)

    def frequencies(counts):
        v = np.asarray(counts, float)/n
        if not np.all((v >= 0) & (v <= 1)):
            raise ValueError("Invalid frequencies")
        return v

    m = len(reference)
    if not 1 <= m <= 80 or np.shape(calibration) != (m+2, 2, 4):
        raise ValueError("Missing phase calibration")
    c, dc, z, dz = angles(frequencies(calibration), e)
    if not (abs(c)+dc < .1 and m*dz < .01):
        raise ValueError("Unresolved terminal phase")
    # Each phase column is a power. The true node has modulus one.
    matrix = np.cumprod(np.broadcast_to(z[:, None], (m, m)), axis=1)
    delta = m*dz*(1+dz)**(m-1)
    # The sine is > .99 and |D|, |Im fringe| <= 1 on the true frequencies.
    imag = (2*e*(1+abs(c))+2*dc)/.99
    error = np.hypot(2*e, imag)+delta
    columns = np.column_stack((fringe(frequencies(reference), c), fringe(frequencies(joint), c)))
    return solve(matrix, columns, error)
