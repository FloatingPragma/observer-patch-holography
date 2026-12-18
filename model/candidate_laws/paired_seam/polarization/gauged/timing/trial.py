"""The neutral pilot and the four active components share a launch appointment."""

from dataclasses import dataclass
from math import sqrt

import numpy as np

from .....reciprocal_seam_v5.spheres import PINS
from .....reciprocal_seam_v6.geometry import load_sphere
from ....conversion import times
from ...law import Law, hopping
from ...selection import transport_bounds
from ..balanced import BALANCED, bounds, forecast
from ..echo import clock, elapsed
from ..law import certificate
from .alignment import align
from .emitter import links
from .invert import durations, flight_tick, outward
from .reader import Band, Sweep, advance, local_advance, overlap, ratio


@dataclass(frozen=True)
class Schedule:
    ticks: tuple[float, float, float] = (.00937, .01131, .00818)
    delays: tuple[float, float, float] = (7.84, 6.37, 8.17)

    def __post_init__(self):
        if (len(self.ticks) != 3 or len(self.delays) != 3
                or not all(0 < h <= .012 for h in self.ticks)
                or not all(.4 <= t <= 14 for t in self.delays)):
            raise ValueError("Outside the declared appointment range")


@dataclass(frozen=True)
class Crossing:
    source: int
    receiver: int
    launch: Sweep
    read: Sweep

    def rates(self, error):
        if self.launch.centre != self.read.centre:
            raise ValueError("Need one common centre record")
        return ratio(advance(self.read, error), advance(self.launch, error, sender=True))


@dataclass(frozen=True)
class Reports:
    departures: tuple[float, ...]
    crossings: tuple[Crossing, Crossing, Crossing]
    local: dict[int, dict[str, tuple[float, ...]]]


def wiring(g, t):
    b = transport_bounds(t).norm_squared
    if 2*.012*sqrt(18**2+b) > .5:
        raise ValueError("Need shorter local ticks")
    a = int(g["nb"][0, 0])
    c = int(g["nb"][a, (g["back"][0, 0]+1) % 3])
    return {0: links(t, b, 0, [0, a, c]), a: links(t, b, a, [a, c]),
            c: links(t, b, c, [c])}


def emit(routes, mixing, schedule):
    homes = tuple(routes)
    ticks = dict(zip(homes, schedule.ticks, strict=True))
    tag = mixing["weak"]
    local = {}
    for x in homes:
        local[x] = {}
        for k, m in dict(mixing, tag=tag).items():
            obs, _ = routes[x][x].counts(m, ticks[x]*np.arange(1, 30, 2))
            local[x][k] = tuple(obs[:, 1].tolist())
    loss, _ = routes[0][0].counts(tag, ticks[0]*np.arange(2, 42, 2))
    _, a, c = homes
    reports = []
    for (x, y), delay in zip(((0, a), (a, c), (0, c)), schedule.delays, strict=True):
        link = routes[x][y]
        reports.append(Crossing(x, y, link.sweep(tag, delay, ticks[x], sender=True),
                                link.sweep(tag, delay, ticks[y])))
    return Reports(tuple(loss[:, 2].tolist()), tuple(reports), local)


def compare(reports, coupling, error):
    """No clock bit, masses, launch delays, tick lengths or generator matrices."""
    first, second, check = reports.crossings
    a, c = first.receiver, second.receiver
    if (len({0, a, c}) != 3 or (first.source, second.source) != (0, a)
            or (check.source, check.receiver) != (0, c) or set(reports.local) != {0, a, c}):
        raise ValueError("Need the three directed comparisons")
    ab, bc, direct = (p.rates(error) for p in reports.crossings)
    predicted = times(ab, bc)
    overlap(predicted, direct)
    unit = flight_tick(reports.departures, error, coupling)
    # Do not narrow the prediction with the last edge or the other local spectra.
    ticks = {0: unit, a: times(unit, ab), c: times(unit, predicted)}
    spectra = {}
    for x, row in reports.local.items():
        spectra[x] = {k: ratio(local_advance(s, error), ticks[x]) for k, s in row.items()}
        overlap(spectra[x]["weak"], spectra[x]["tag"])
    for k in ("colour", "weak", "tag"):
        overlap(*(s[k] for s in spectra.values()))
    return {"ticks": ticks, "via_middle": predicted, "direct": direct,
            "first": ab, "second": bc, "local": spectra}


def calculate(level, schedule=Schedule(), radius=1e-10, coarse_radius=1e-4):
    g = load_sphere(level)
    t = hopping(g)
    routes = wiring(g, t)
    r = certificate(g).magnitude
    truth = {k: v[0]*r for k, v in Law().blocks().items()}
    reports = emit(routes, truth, schedule)
    # Enclose all runs whose final contrasts are within radius of their expectations.
    error = 2*radius
    coarse = [align(p.launch, p.read, 2*coarse_radius) for p in reports.crossings]
    relative = {
        x: ratio(local_advance(row["weak"], 2*coarse_radius),
                 local_advance(row["colour"], 2*coarse_radius))
        for x, row in reports.local.items()
    }
    result = compare(reports, outward(t, 0), error)
    at_zero = result["local"][0]
    standard = elapsed(clock(schedule.ticks[0]), error)
    overlap(result["ticks"][0], standard)
    setup = bounds(g, t, BALANCED, Band(.097, .103),
                   {k: at_zero[k] for k in ("weak", "colour")})
    transfers = []
    for p in reports.crossings:
        x, y = p.source, p.receiver
        cover = durations(routes[x][y], at_zero["tag"], p.read.centre, error)
        windows = []
        for delay in cover:
            row = {"duration": delay, "source_ticks": ratio(delay, result["ticks"][x]),
                   "receiver_ticks": ratio(delay, result["ticks"][y])}
            if x == 0:
                row["whole_band"] = forecast(t, setup, delay, (y,))
                row.update(forecast(t, setup, delay, (y,), refine=True))
            windows.append(row)
        transfers.append({"source": x, "receiver": y, "pilot": p.read.centre, "windows": windows})
    return {
        "level": level, "sha256": PINS["levels"][str(level)]["archive"],
        "clock_check_only": standard, "comparison": result, "setup": setup,
        "alignment_radius": coarse_radius, "flip_only": coarse,
        "local_weak_over_colour": relative,
        "appointments": transfers, "reports": reports,
    }
