"""An extra five-cycle comparison at one home. Evaluate both trial geometries."""
import json
from math import pi, sqrt

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

from . import appointment_chart as chart, return_fringe as rf
from .charge_choice import booking
from .law import HERE


def cycle():
    step = np.roll(np.eye(5), 1, axis=0)
    return (2*np.eye(5)-step-step.T)/2


def overlap(home_angle, journey, *, mode=2):
    """Propagate the relative excitation in two registers through every leg."""
    if mode not in (1, 2):
        raise ValueError("use the lower or upper gap")
    generator = cycle()/((5-sqrt(5))/4)
    ground = np.ones(5)/sqrt(5)
    excited = np.exp(2j*pi*mode*np.arange(5)/5)/sqrt(5)
    start = (np.outer(ground, excited)+np.outer(excited, ground))/sqrt(2)
    # First index stays with the owner. Second index follows the vacancy or double.
    pair = expm(-1j*home_angle*generator)@start
    for angle in journey:
        pair = pair@expm(-1j*angle*generator).T
    p = float(abs(np.vdot(start, pair))**2)
    if not 0 <= p <= 1+1.e-10:
        raise ArithmeticError("lost normalization")
    return min(p, 1.)


def exposure(info, path, spec, trial, growth):
    """Walk the scheduled appointments and integrate both rest and flight."""
    mesh = chart.reader.layout(info)
    starts = np.asarray(trial["offsets"])
    n, period = spec["winding"], spec["period"]
    base, finish = chart.itinerary(mesh, starts, n, 4)
    address = {tuple(p):k for k, p in enumerate(mesh.pair)}
    xyz = trial["radius"]*chart.moment_map.bearings(info)
    opened = path["start"]+starts[path["home"]]*period
    last = opened
    spans = []
    for arm in path["legs"]:
        homes = arm["homes"]
        for a,b in zip(homes, homes[1:]):
            edge = address[min(a,b), max(a,b)]
            depart = arm["end"]-1+base[edge]+2*period
            dist = np.linalg.norm(xyz[b]-xyz[a])
            # Solve from the timelike side of the light crossing. Avoid
            # evaluating a proper time before the signal could arrive.
            light = -np.log1p(-growth*dist*np.exp(growth*depart))/growth if growth else dist
            def deficit(span):
                return span-chart.proper(growth, depart, dist, span)-period
            length = brentq(deficit, light+1.e-10, 2*period, xtol=1.e-15)
            if depart < last or depart+length > arm["end"]-1+finish[edge]+1.e-12:
                raise ValueError("infeasible flight")
            spans.extend([depart-last, chart.proper(growth, depart, dist, length)])
            last = depart+length
    spans.append(opened+path["age"]-last)
    if min(spans) < -1.e-12:
        raise ValueError("negative rest")
    return np.array(spans)


def evaluate(key, spec, paths):
    info, *_ = booking(key)
    out = []
    rate = pi/6+2*pi*spec["winding"]
    for row in paths:
        path = row["path"]
        reference = path["age"]*rate
        readings = []
        for growth in (0., .001):
            spans = exposure(info, path, spec, spec["records"][key], growth)
            angles = rate*spans
            readings.append(dict(growth=growth, proper=float(spans.sum()),
                                 lower=overlap(reference, angles, mode=1),
                                 upper=overlap(reference, angles)))
        out.append(dict(home=path["home"], proposed=readings))
    return out


if __name__ == "__main__":
    spec = json.loads((HERE/"appointment_chart.json").read_bytes())
    print(json.dumps({key:evaluate(key, spec, rf.local_routes(key)["returns"])
                      for key in rf.LOCAL}, indent=2, allow_nan=False))
