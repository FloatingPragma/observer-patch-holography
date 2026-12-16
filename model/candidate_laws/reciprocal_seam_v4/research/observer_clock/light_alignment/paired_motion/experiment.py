"""Compare the electric work and motion of both marks on the same paired releases."""

import json

import numpy as np

from ..... import dynamics
from .....openwave.row_26 import screen_inputs, screen_patch
from . import charge, clock, contacts, echo, electric, survey


def reference(data, mode):
    weights = charge.rates(data, mode)
    lap = charge.kinetic(data, weights)
    i, j = data.edges.T
    degree = np.bincount(data.edges.ravel())
    complete = degree == 16
    bad = np.bincount(np.r_[i[~complete[j]], j[~complete[i]]], minlength=len(degree))
    delta = data.positions[i]-data.positions[j]
    if np.max(np.sum(delta**2, axis=1)) > 1+1e-12:
        raise ValueError("Check phase step")
    local = np.zeros((len(degree), 3, 3))
    products = weights[:, None, None]*delta[:, :, None]*delta[:, None, :]
    for end in (i, j):
        np.add.at(local, end, products)
    spread = np.ptp(local[complete], axis=0)
    if abs(spread).max() > 1e-12:
        raise ValueError("Complete neighbourhoods disagree")
    k = local.mean(axis=0)
    unit = np.ones(len(degree))/np.sqrt(len(degree))
    np.testing.assert_allclose(k, charge.curvature(data, weights, unit, data.optics),
                               rtol=0, atol=1e-10)
    return weights, lap, k, dict(complete=int(sum(complete)), deep=int(sum(complete & (bad == 0))),
                                 full=local[complete][0].tolist(), mean=k.tolist(),
                                 maximum=float(max(lap.diagonal())))


def purchase(row, error):
    """Two copies joined at their ground, with the same controller on each."""
    low = row["floor"]-error
    high = row["price"]+error
    # Compare one additional electric rung per carrier, keeping the old column.
    step = 1/dynamics.PHASE_DENOMINATOR
    credit = 2*high+step
    if not credit < 2*(low+step):
        raise ValueError("Unresolved common price")
    success = (credit-2*high)/(credit-2*low)
    return dict(interval=[low, high], credit=credit, success=success, extra=step,
                common_floor=2*(low+step), opposite_floor=2*low)


def experiment():
    data = survey.recover()
    signals = contacts.compare(data)
    paths = echo.compare(data)
    bills, other, evidence = electric.calibrate(data)
    graph = {key: survey.census(data, mask) for key, mask in (
        ("one", data.count == 1), ("two", data.count == 2), ("all", data.count > 0))}
    graphs, runs = {}, {}
    for mode in ("single", "equal", "relay"):
        weights, lap, neutral, graphs[mode] = reference(data, mode)
        if mode == "single":
            continue
        if mode == "relay":
            pulses = [clock.propagate(lap, data.optics, t) for t in clock.STOPS]
        arms = {}
        for label, table in bills.items():
            prices = table[data.terminals]
            cases = dict(shared=prices.mean(axis=1))
            if mode == "relay":
                cases.update(first=prices[:, 0], second=prices[:, 1])
            results = {}
            for case, price in cases.items():
                later = mode == "relay" and case == "shared"
                home = data.homes[0] if later and label == "terminal" else None
                run = charge.compare(data, weights, lap, neutral, price,
                                     pulses if later else None, home)
                run["purchase"] = purchase(run, evidence["error"])
                results[case] = run
            arms[label] = results
        runs[mode] = arms
        if mode == "relay":
            repeat = other["terminal"][data.terminals].mean(axis=1)
            check = charge.compare(data, weights, lap, neutral, repeat, signals=pulses,
                                   home=data.homes[1])
    adjusted = [runs["relay"][key]["shared"] for key in ("terminal", "occurrence")]
    return dict(manifest=screen_inputs.MANIFEST, extract=screen_inputs.EXTRACT,
                contacts=screen_patch.PIN, homes=data.homes, reports=len(data.reports),
                calibration=data.arrival, graph=graph, comparisons=graphs, paths=paths,
                signals=signals, electric=evidence, results=runs, repeat=check,
                common=clock.common(adjusted))


if __name__ == "__main__":
    print(json.dumps(experiment(), indent=2, allow_nan=False))
