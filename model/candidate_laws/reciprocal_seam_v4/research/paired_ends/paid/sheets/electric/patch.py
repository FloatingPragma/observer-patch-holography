"""Terminal measurements on a finite square, retaining all lower destinations."""

import argparse
from dataclasses import dataclass
from itertools import product
import json
from math import pi, sqrt

import numpy as np

from .... import guide
from ... import spatial
from ...read import Unresolved, intersects
from .. import ORIGIN, T, bench
from . import recoil, returns as det
from .contact import flip_probability

SIZE = 8*T
SEED = 4077605839
LAUNCHES = (det.X, det.XX, det.Y, det.YY)


def form(index, width):
    """Squared projection of a uniform interval on one surface harmonic."""
    f = np.asarray(index)/SIZE
    return (width/SIZE)*(np.sinc(width*f)/np.sinc(f))**2


def second_moment(width):
    # The first row of the internal link is d times the first unit row.
    # Uniform normal averaging is exact on trigonometric degree four.
    i = np.arange(SIZE)
    angle = 2*pi*i/SIZE
    extra = (1-np.cos(angle))**2/2
    means, variances, speeds = [], [], []
    for weight in (form(i, width), form(i, width), np.ones(SIZE)/SIZE):
        mean = weight @ extra
        means.append(mean)
        variances.append(weight @ (extra-mean)**2)
        speeds.append(weight @ np.sin(angle)**2)
    d2 = (1+sum(means))**2+sum(variances)
    return T**2*(spatial.SLOPE**2*sum(speeds)+(guide.RATE/4)**2*d2)


@dataclass(frozen=True)
class Destination:
    price: float
    weight: float
    booked: float
    offer: det.Offer


def destinations(width, side):
    if width not in (1, 128) or side not in (1, -1):
        raise ValueError("Unregistered aperture or bank")
    data = {}
    for i, j in product(range(-2, 3), repeat=2):
        if i*i+j*j > 5:
            continue
        word = i, j, 0
        h, tap, fees = det.port(bench.Array(), word, "common")
        offer = fees[side, 0]
        factor = form(i, width)*form(j, width)
        data[word] = Destination(side*h[offer.location], factor*tap[offer.location],
                                 factor*offer.overlap, offer)
    return data


def distribution(dest, word, preparation):
    if preparation not in ("single", "blocked", "other"):
        raise ValueError("Unknown preparation")
    moving, rest = dest[word], dest[ORIGIN]
    if moving.price >= .72:
        raise ValueError("Extend the destination bound")
    gains = []
    bins = {}
    for k, item in dest.items():
        gain = moving.price-item.price
        if gain <= 0:
            continue
        available = 0 if k == ORIGIN and preparation == "blocked" else item.weight
        prob = 4*moving.booked*available
        gains.append((gain, prob))
        index = int(np.rint(det.GRID*gain))
        for j in range(max(1, index-1), index+2):
            area = det.cdf((j+.5)/det.GRID-gain)-det.cdf((j-.5)/det.GRID-gain)
            if prob*area > 0:
                bins[j] = bins.get(j, 0.)+prob*area
    top = max(gains)[1]*flip_probability()
    correction = 4*moving.booked*moving.price
    orders = [moving.offer]
    if preparation != "single":
        if preparation == "blocked":
            correction += 4*rest.booked*rest.price
        orders.append(rest.offer)
    return bins, orders, top, correction


def cost(width, correction):
    """Conditional target energy gain on a flip, before resolving bins."""
    maximum = T*sqrt(3*spatial.SLOPE**2+(9*guide.RATE/4)**2)
    if 2*maximum+bench.WIDTH >= 1024:
        raise ValueError("Insufficient reserve")
    w2 = second_moment(width)
    return 2*np.array([w2/maximum, sqrt(w2)])-correction


def sample(width, side, rng):
    dest = destinations(width, side)
    output = []
    for word in LAUNCHES:
        readings = {}
        for state in ("single", "blocked", "other"):
            bins, orders, top, correction = distribution(dest, word, state)
            readings[state] = dict(**det.events(bins, rng), **det.attempts(orders, rng, 1),
                                   expected_highest=det.REPEATS*top,
                                   expected_returns=det.REPEATS*flip_probability()*sum(bins.values()),
                                   cost=cost(width, correction))
        output.append(readings)
    return output


def weigh(records):
    if len(records) != 4:
        raise ValueError("Incomplete launches")
    maxima, controls = [], []
    for trial in records:
        single, _ = recoil.clusters(trial["single"], 1)
        blocked, _ = recoil.clusters(trial["blocked"], 2)
        other, _ = recoil.clusters(trial["other"], 2)
        if not single or not other:
            raise Unresolved("No resolved maximum")
        maxima.append(single[-1]+recoil.SIGNS*recoil.TOL)
        controls.append(bool(intersects(single[-1], other[-1])
                             and (not blocked or blocked[-1][1] < single[-1][0])))
    x = recoil.doubled(*maxima[:2])
    y = recoil.doubled(*maxima[2:])
    return dict(x=x, y=y, agreement=bool(intersects(x, y)), controls=controls)


def run(seed=SEED, raw=False):
    rng = np.random.default_rng(seed)
    panels = {}
    for width in (128, 1):
        for bank, side in (("L", 1), ("R", -1)):
            data = sample(width, side, rng)
            try:
                result = weigh(data)
            except Unresolved as exc:
                result = dict(unresolved=str(exc))
            result["expected_highest"] = [t["single"]["expected_highest"] for t in data]
            panels[f"{bank}{width}"] = dict(data=data, report=result) if raw else result
    return panels


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", action="store_true")
    print(json.dumps(run(raw=parser.parse_args().raw), default=np.ndarray.tolist,
                     indent=2, allow_nan=False))
