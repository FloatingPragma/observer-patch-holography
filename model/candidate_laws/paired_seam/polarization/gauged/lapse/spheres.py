"""Initial local responses on the full sphere, with a finite exposure bound."""

from dataclasses import dataclass
from math import fsum, sqrt

import numpy as np

from .....reciprocal_seam_v5.spheres import PINS
from .....reciprocal_seam_v6.geometry import load_sphere
from ....reader import Band
from ...law import Law, hopping
from ...selection import transport_bounds
from ..law import MEAN, ORDER, prices
from ..timing.invert import return_stencil
from ..timing.reader import stencil
from .reader import infer_mixing, network, reconstruct, relative


ORDER_LOG = 20
RADIUS = 1e-28


def clock_rates(g, flux, strength):
    """Endpoint response to the electric cost, with no supplied sign orientation."""
    e = np.asarray(flux)
    if (e.shape != g["ei"].shape or not np.issubdtype(e.dtype, np.integer)
            or not np.isfinite(strength) or strength < 0):
        raise ValueError("Invalid electric word or response")
    cost = prices()[e % ORDER]
    incident = sum(np.bincount(g[k], weights=cost, minlength=g["n"]) for k in ("ei", "ej"))
    return 1/(1+strength*incident)


def word(g, split):
    """Move one colour occupation. Give a local certificate of Gauss at all homes."""
    e = np.zeros(len(g["ei"]), dtype=int)
    a = int(g["nb"][0, 0])
    q = np.zeros(g["n"], dtype=int)
    if split:
        e[(g["ei"] == 0) & (g["ej"] == a)] = -1
        q[0], q[a] = 1, -1
    check = np.zeros_like(q)
    np.add.at(check, g["ei"], -e)
    np.add.at(check, g["ej"], e)
    if np.any((check-q) % ORDER):
        raise ArithmeticError("Wrong launch flux")
    return e


@dataclass(frozen=True)
class Exposure:
    norm: float
    tick: Band
    instrument: str
    count_radius: float
    derivative_error: float


def exposure(g, t, radius=RADIUS):
    """Applies to one occupation per component, both link prices equal to one."""
    if not 0 <= radius < 1:
        raise ValueError("Invalid reading error")
    norm = (5*(float(abs(t).sum(axis=1).max())+12)
            + 2*MEAN*len(g["ei"]) + 2*len(g["corner_loops"]))
    q = .06
    tick = Band(.02/(2*norm), q/(2*norm))
    # Bound either logarithm tail, and both uses of the count interval.
    tail = q**(ORDER_LOG+1)/(1-q)
    err = 2*(tail + radius*2**(ORDER_LOG+1))
    return Exposure(norm, tick, "moving", radius, err)


def held_exposure(t, radius):
    """Freeze the fluxes, retain all neutral hops and both spin slots."""
    norm = sqrt(12**2+transport_bounds(t).norm_squared)
    tick = Band(.014, .016)
    if not (0 <= radius < 1 and 2*norm*tick.high <= .5):
        raise ValueError("Invalid held exposure")
    w, tail = stencil(15, .5)
    slope = 4*(tail+radius*fsum(map(abs, w))+1e-14)
    w, tail = return_stencil(20)
    curvature = 2*(tail+radius*fsum(map(abs, w))+1e-14)
    return Exposure(norm, tick, "held", radius, max(slope, curvature))


def ratios(rates, routing, total, budget):
    """Enclose all finite estimates around the analytic derivatives. Withhold home 0."""
    m = 2*Law().blocks()["weak"][0]
    # Remove the unknown h^2 and h respectively, bounding at the shortest tick.
    loss = rates*(routing @ rates)*total
    tilt = m*rates
    h = budget.tick.low
    ds = budget.derivative_error/(2*h)
    dp = budget.derivative_error/(2*h*h)
    if np.any(loss <= dp) or np.any(tilt <= ds):
        raise ValueError("Insufficient resolution")
    low = (loss-dp)/(tilt+ds)**2
    high = (loss+dp)/(tilt-ds)**2
    return [Band(float(a), float(b)) for a, b in zip(low, high, strict=True)]


def compare_sphere(level, strength=1., *, held=False, radius=None):
    g = load_sphere(level)
    t = hopping(g)
    routing, total = network(t, 2)
    if radius is None:
        radius = 1e-10 if held else RADIUS
    limits = held_exposure(t, radius) if held else exposure(g, t, radius)
    base = clock_rates(g, word(g, False), strength)
    split = clock_rates(g, word(g, True), strength)
    active = ratios(split, routing, total, limits)
    mixing = infer_mixing(routing, total, active)
    readings = relative(active, ratios(base, routing, total, limits))
    rates, predicted = reconstruct(routing, readings[1:])
    if predicted.low > readings[0].high or predicted.high < readings[0].low:
        raise ValueError("Incompatible return at the withheld source")
    for band, value in zip(rates, split/split[0], strict=True):
        if not band.low <= value <= band.high:
            raise ArithmeticError("Lost a compatible home")
    first = int(g["nb"][0, 0])
    second = int(g["nb"][first, (g["back"][0, 0]+1) % 3])
    return {"level": level, "homes": g["n"], "sha256": PINS["levels"][str(level)]["archive"],
            "strength": strength, "budget": limits, "selected": (0, first, second),
            "single_preparation_mixing": mixing,
            "relative_to_zero": [rates[x] for x in (0, first, second)],
            "largest_width": max(r.high-r.low for r in rates),
            "held_zero": predicted, "unblinded_zero": readings[0]}
