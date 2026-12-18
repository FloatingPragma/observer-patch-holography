"""Observer 0 compares the two weak launches on the same local gate."""

from dataclasses import dataclass
from math import cos, pi, sin, sqrt

import numpy as np

from ....conversion import times
from ....reader import Band
from ..lapse.path import HOMES
from ..timing.reader import local_advance, ratio
from .law import generator, strengths
from .path import source_vector, wiring


COUNT = 32768
STRIDE = 12
CEILING = 80.
RADIUS = 1e-6


@dataclass(frozen=True)
class Returns:
    sine: tuple[float, ...]
    product: np.ndarray


def moments(energy, weights, step, shifts):
    """Spectral implementation of the two quadratures of a local four-mode return."""
    out = np.empty((len(shifts), weights.shape[1]), complex)
    for start in range(0, len(out), 256):
        sl = slice(start, start+256)
        out[sl] = np.exp(-1j*step*shifts[sl, None]*energy) @ weights
    return out


def emit(h, tick):
    if not (0 < 2*CEILING*tick*STRIDE < pi and abs(h).sum(axis=1).max() <= CEILING):
        raise ValueError("No unaliased return guarantee")
    energy, states = np.linalg.eigh(h.toarray())
    launches = np.column_stack([source_vector((c, c, c, w))
                                for c in (-1, 1) for w in (-1, 1)])
    weights = abs(states.T @ launches)**2
    shifts = np.r_[np.arange(1, 30, 2), STRIDE*np.arange(COUNT)]
    readings = moments(energy, weights, tick, shifts)
    # Opposite launch phases remove a common reference rotation.
    diff = readings[:, 1::2]*readings[:, ::2].conj()
    products = tuple(Returns(tuple(-row[:15].imag), row[15:]) for row in diff.T)
    return products, readings[15:], energy, states, launches


def majority(record, tick, radius=RADIUS):
    """Certify a spectral majority from a finite train, without energies or weights."""
    p = np.asarray(record.product)
    if not 0 <= radius < 1:
        raise ValueError("Invalid quadrature radius")
    single = sqrt(2)*radius
    error = single*(2+single)+1e-10
    if (p.shape != (COUNT,) or not np.isfinite(p).all()
            or np.any(abs(p) > 1+error) or abs(p[0]-1) > error
            or tick.low <= 0 or tick.high*STRIDE*2*CEILING >= pi):
        raise ValueError("Invalid quadratures or clock branch")
    # Each raw quadrature has the same error. Bound the complex product error.
    k = np.arange(COUNT)
    bins = 8*COUNT
    result = (2*bins*np.fft.ifft((1-k/COUNT)*p, n=bins).real-p[0].real)/COUNT
    index = int(result.argmax())
    at = float(np.fft.fftfreq(bins)[index]*2*pi)
    width = 8/COUNT
    leakage = (COUNT*sin(width/2))**-2
    mass = (float(result[index])-error-leakage)/(1-leakage)
    if mass <= .5 or abs(at)+width >= pi:
        return None
    angles = Band(at-width, at+width)
    values = [a/(STRIDE*t) for a in angles for t in tick]
    return {"weight_at_least": mass, "frequency": Band(min(values), max(values)),
            "peak_bin": index, "peak": float(result[index])}


def read(record, tick, error=RADIUS):
    """Read the centroid separately from the majority of spectral weight."""
    if len(record.sine) != 15 or not 0 <= error < 1:
        raise ValueError("Need the complete odd contrasts and a quadrature radius")
    single = sqrt(2)*error
    derivative = local_advance(record.sine, single*(2+single)+1e-10)
    return {"centroid": ratio(derivative.scale(2), tick),
            "majority": majority(record, tick, error)}


def spectroscopy(measurement):
    calibration = measurement["trials"][0]
    comparison = calibration["comparison"]
    # C has no initial source or adjacent cost in this preparation.
    far = comparison["far_over_zero"]
    tick = ratio(times(comparison["responses"][0].tilt, far),
                 comparison["mixing_from_far_edge"])
    scales = measurement["exchange_control"]
    if scales is None:
        scales = strengths(measurement["counter"])
    h = generator(wiring(), measurement["rule"], control=scales, probe=False)
    products, arms, energy, states, launches = emit(h, calibration["emitter_ticks"][0])
    negative, positive = products
    minus, plus = read(negative, tick), read(positive, tick)
    result = {"pilot_tick": tick, "count": COUNT, "stride": STRIDE,
              "quadrature_radius": RADIUS, "negative_colours": minus, "positive_colours": plus,
              "paired_mean": (minus["centroid"]+plus["centroid"]).scale(.25)}
    if minus["majority"] and plus["majority"]:
        result["paired_majority_intervals"] = (
            minus["majority"]["frequency"]+plus["majority"]["frequency"]).scale(.25)
    far_tick = ratio(comparison["responses"][HOMES[2]].tilt, comparison["mixing_from_far_edge"])
    result["receiver_tick"] = far_tick
    errors = check_spectrum(h, energy, states)
    result["spectral_residual"] = errors
    result["launches"] = [
        transfer(energy, states, errors, launches[:, j], arms[:, j], tick, far_tick)
        for j in range(4)]
    return result


@dataclass(frozen=True)
class Errors:
    polar: float
    operator: float


def check_spectrum(h, energy, states):
    """Residual with respect to the orthogonal polar factor of the computed basis."""
    defect = float(np.linalg.norm(states.T @ states-np.eye(len(energy)))) + 1e-12
    if not defect < 1:
        raise ArithmeticError("Unresolved basis")
    polar = defect/(1+sqrt(1-defect))
    residual = float(np.linalg.norm(h @ states-states*energy))
    return Errors(polar, residual+2*CEILING*polar+1e-10)


def together_lower(weight, survival):
    """Composition of two lower bounds on projection lengths."""
    return max(0., weight*survival-sqrt((1-weight**2)*(1-survival**2)))**2


def transfer(energy, states, errors, launch, train, tick, receiver_tick):
    """Use the observer's frequency window, without filtering the actual launch."""
    observed = majority(Returns((), train), tick)
    if observed is None:
        return {"majority": None}
    window = observed["frequency"]
    selected = (window.low <= energy) & (energy <= window.high)
    result = {"majority": observed, "rank": int(selected.sum())}
    if result["rank"] != 2:
        return result
    e = energy[selected]
    outside = energy[~selected]
    gap = float(np.min(abs(e[:, None]-outside)))
    if gap <= 2*errors.operator or np.any(
            (energy >= window.low-errors.operator) & (energy <= window.high+errors.operator)
            & ~((energy > window.low+errors.operator) & (energy < window.high-errors.operator))):
        raise ArithmeticError("Unresolved band boundary")
    v = states[:, selected]
    projector_error = 2*errors.operator/(gap-errors.operator)
    sites = np.indices((6,)*4).reshape(4, -1)//2
    apart = ~np.all(sites == sites[0], axis=0)
    leakage = np.linalg.norm(v[apart], 2)+errors.polar+projector_error
    joint = sqrt(max(0., 1-leakage**2))
    weight = max(0., min(1., np.linalg.norm(v.T @ launch)-errors.polar-projector_error))
    result.update(separation=gap-2*errors.operator, projection_weight=weight**2,
                  joint_in_band=joint**2, joint_unfiltered=together_lower(weight, joint))

    # Observer C tests the very same local parity word as at launch.
    target = np.roll(launch.reshape((6,)*4), 4, axis=(0, 1, 2, 3)).ravel()
    products = (launch @ states)*(target @ states)
    a, b = products[selected]
    if a*b >= 0:
        return result
    split = float(e[1]-e[0])
    turns = round(pi/(split*(sum(receiver_tick)/2)))
    duration = receiver_tick.scale(turns)
    miss = max(abs(split*t-pi) for t in duration)
    if miss >= pi:
        return result
    floor = (abs(a)+abs(b))*cos(miss/2)-sum(abs(products[~selected]))
    floor -= duration.high*errors.operator+(2+errors.polar)*errors.polar
    result.update(splitting=split, receiver_ticks=turns, duration=duration,
                  matched_arrival=max(0., float(floor))**2)
    return result
