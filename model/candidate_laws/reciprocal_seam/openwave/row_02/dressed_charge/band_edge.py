"""Infer a charged band edge from only three moving lines and test a different clock."""

from dataclasses import asdict, dataclass
import json
from math import hypot, pi, sin, sqrt

import numpy as np
from scipy.linalg import eigh_tridiagonal

from .phase_consistency import doubled_errors
from . import alternating_source as source
from . import band_clock as clock


@dataclass(frozen=True)
class Fit:
    center: tuple
    speed2: tuple
    edge: tuple
    inertia: tuple


def measured_matrix(squares, gain):
    """Tridiagonal form, with the energy of the parked first position removed."""
    cost = (np.array(squares, float)-squares[0])/36
    degree = np.full(len(cost), 2)
    degree[[0, -1]] = 1
    diagonal = cost+gain*degree/2
    hopping = np.full(len(cost)-1, -gain/2)
    # Spectrum must fit within the central half of the 1/3 clock.
    if max(abs(diagonal)+degree*gain/2) >= pi/(2*clock.STEP):
        raise ValueError("Check clock bandwidth.")
    return diagonal, hopping


def acquire(squares, gain, rng):
    diagonal, hopping = measured_matrix(squares, gain)
    spectrum = eigh_tridiagonal(diagonal, hopping, eigvals_only=True)
    counts = clock.sample_bins(spectrum, rng)
    return clock.recover(counts, len(squares))


def indices(n):
    """Even open chain, positive branch, with q = r*pi/n."""
    if n < 24 or n % 2:
        raise ValueError("Expected an even path with at least eleven moving pairs.")
    return tuple(n//2+r for r in (1, 4, 10))


def infer(three, error, n, lattice=True):
    """The inverse gets three frequencies and a resolution, no field or gain."""
    (i, j, k) = indices(n)
    if len(three) != 3 or error < 0:
        raise ValueError("Expected three lines with a common nonnegative error.")
    y = [pi*(r-n//2)/n for r in (i, j, k)]
    y1, y2, y3 = [(sin(x) if lattice else x)**2 for x in y]
    a, b = y2-y1, y3-y1
    first, second, third = map(float, three)
    u, w = second-first, third-first
    e, v = [], []
    if not (u-2*error > 0 and w-u > 4*error and (u-2*error)*b > (w+2*error)*a):
        raise ValueError("Unresolved inverse or inconsistent slopes.")
    for sign in (-1, 1):
        p, q = u-sign*2*error, w+sign*2*error
        den = p*b-q*a
        e.append((a*q*q-b*p*p)/(2*den))
        v.append(p*q*(q-p)/den)
    lower = e[0]**2-v[1]*y1
    if e[0] <= 0 or lower <= 0:
        raise ValueError("No resolved positive band edge.")
    edge = (sqrt(lower), sqrt(e[1]**2-v[0]*y1))
    return Fit((first-error-e[1], first+error-e[0]), tuple(v), edge,
               (edge[0]/v[1], edge[1]/v[0]))


def forecast(fit, n, lattice=True):
    """All lines including the two boundary modes with no momentum assigned."""
    m = n//2
    lo, hi = np.empty(n), np.empty(n)
    for r in range(1, m):
        q = pi*r/n
        p = sin(q) if lattice else q
        a, b = (hypot(d, p*sqrt(v)) for d, v in zip(fit.edge, fit.speed2, strict=True))
        lo[m+r], hi[m+r] = fit.center[0]+a, fit.center[1]+b
        lo[m-r], hi[m-r] = fit.center[0]-b, fit.center[1]-a
    j, k = (sqrt(x)/2 for x in fit.speed2)
    a, b = hypot(j, fit.edge[0]), hypot(k, fit.edge[1])
    lo[0], hi[0] = fit.center[0]-k-b, fit.center[1]-j-a
    lo[m], hi[m] = fit.center[0]-k+a, fit.center[1]-j+b
    return lo, hi


def evaluate(squares, gain, rng):
    n = len(squares)
    lines, radius = acquire(squares, gain, rng)
    chosen = indices(n)
    three = lines[list(chosen)]
    fit = infer(three, radius, n)
    lo, hi = forecast(fit, n)
    held = [i for i in range(n) if i not in chosen]
    if np.any((lines[held] < lo[held]-radius) | (lines[held] > hi[held]+radius)):
        raise ArithmeticError("A held line missed the predicted range.")
    # Compare the same moving lines using pitch phase directly. Exclude the
    # two exceptional modes, whose formula was derived only for the path.
    pitch = infer(three, radius, n, lattice=False)
    alt_lo, alt_hi = forecast(pitch, n, lattice=False)
    misses = [i for i in held if i not in (0, n//2)
              and not alt_lo[i]-radius <= lines[i] <= alt_hi[i]+radius]
    if n-1 not in misses:
        raise ArithmeticError("The high-frequency control did not discriminate.")
    return dict(gain=gain, readings=lines.tolist(), error=radius, fitted=chosen,
                estimate=asdict(fit), interval_lo=lo.tolist(), interval_hi=hi.tolist(),
                held=len(held), pitch_estimate=asdict(pitch), pitch_misses=misses)

DELAYS = np.array([2**k for k in range(19)])
TRIALS = 2**15


def standing_reader(squares, gain):
    """Fixed pulse and terminal filters, constructed without energy parameters."""
    n = len(squares)
    if n % 2 == 0:
        raise ValueError("The rest arm needs an odd number of positions.")
    sites = np.arange(1, n+1)
    odd = sites % 2 == 1
    envelope = np.sin(pi*sites/(n+1))
    u, v = (envelope*mask for mask in (odd, ~odd))
    u /= np.linalg.norm(u)
    v /= np.linalg.norm(v)
    rest = np.zeros(n)
    rest[::2] = (-1.)**np.arange((n+1)//2)
    rest /= np.linalg.norm(rest)
    # Quarter turn in the real u,v plane. The rest envelope is orthogonal.
    frame = np.array([u, v]).T
    turn = np.eye(n)+frame @ np.array([[-1., -1.], [1., -1.]]) @ frame.T
    values, states = eigh_tridiagonal(*measured_matrix(squares, gain))

    def evolve(x, delay):
        return states @ (np.exp(-1j*clock.STEP*delay*values)*(states.T @ x))

    laws = []
    for delay in DELAYS:
        first = evolve((rest+u)/sqrt(2), delay)
        out = turn.T @ evolve(turn @ first, delay)
        a, b = u @ out, rest @ out
        outside = np.linalg.norm(out-a*u-b*rest)**2
        laws.append([[abs(a+hand*b)**2/2, abs(a-hand*b)**2/2, outside]
                     for hand in (1, -1j)])
    return np.array(laws)


def invert_echo(counts):
    """The measured complex hand turns at twice the signed rest frequency."""
    if (counts.shape != (len(DELAYS), 2, 3) or np.any(counts < 0)
            or np.any(counts.sum(axis=-1) != TRIALS) or counts[..., 2].any()):
        raise ValueError("Missing or leaked standing comparison.")
    real, imag = ((counts[..., 0]-counts[..., 1])/TRIALS).T
    z = real+1j*imag
    # Allocate .005 to the echo. The phase-bank error is independently <.005.
    radius = 2*sqrt(np.log(4*len(z)/.005)/TRIALS)
    if np.max(abs(abs(z)-1)) > radius:
        raise ValueError("The standing comparison lost coherence.")
    err = np.arcsin(radius)
    errors = (-err, err)
    theta = 0.
    for i, phase in enumerate(-np.angle(z)):
        if not i and abs(phase)+err >= pi:
            raise ValueError("The first echo is unresolved.")
        if i:
            phase += 2*pi*round((2*theta-phase)/(2*pi))
            errors = doubled_errors(errors, phase-2*theta, err, "The echo does not have a single frequency.")
        theta = phase
    return tuple(float((theta+s*err)/(2*clock.STEP*DELAYS[-1])) for s in (-1, 1))


def run():
    rng = np.random.default_rng(2026120113)
    squares = source.verify(*source.source())[2]
    predictions = [evaluate(squares, gain, rng) for gain in (1., .5)]
    # Independent addresses. The comparator does not receive fit parameters.
    held = source.terminated_squares()
    laws = standing_reader(held, 1.)
    counts = np.array([[rng.multinomial(TRIALS, law) for law in pair] for pair in laws])
    interval = invert_echo(counts)
    for result in predictions:
        lo, hi = result["estimate"]["edge"]
        if hi < interval[0] or interval[1] < lo:
            raise ArithmeticError("The stationary measurement missed the moving forecast.")
    mismatched = standing_reader(held, .5)
    return dict(moving=predictions, echo=interval, counts=counts.tolist(),
                half_gain_leakage=mismatched[:, 0, 2].tolist())


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
