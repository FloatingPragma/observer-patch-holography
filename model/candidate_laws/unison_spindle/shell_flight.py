"""Carry an ordinary Spindle hand freely between the fast shell's appointments."""
from dataclasses import dataclass
import json

import numpy as np
from flint import arb, ctx

from . import charged_flight as cf, clock, coast, phase_support as support, spacing, winding

KEYS = tuple(k for k in cf.bookings() if k.startswith("L2"))
ERROR = 3.e-5


@dataclass
class Panel:
    tracks: np.ndarray
    paths: list
    nominal: np.ndarray
    doublet: np.ndarray
    signs: np.ndarray


def read(key):
    """Use only the read mask until the paths and predictions are frozen."""
    info, tape, signs = cf.delivery(key)
    mesh = clock.reader.layout(info)
    legs, _ = winding.plan(info)
    slots = np.diff(legs, axis=1).ravel()
    mask = signs != 0
    d = clock.design(info, tape["lo"][:cf.STOP]-tape["hi"][:cf.STOP], mask[:cf.STOP])
    data, groups = coast.paths(info, tape, mask, mesh, d)
    track, _ = cf.traces(info, mask)
    lookup = {(a["write"], a["end"]): i for i, a in enumerate(track)}
    track = track[[lookup[k, h] for k, h in zip(data["write"], data["receiver"], strict=True)]]
    if not np.array_equal(data["age"], track["age"]):
        raise ArithmeticError("different exposure")
    ids = np.flatnonzero(data["age"] <= 3)
    paths = [[(int(slots[a[i] % len(slots)]), g[i]) for a, g in groups if i < len(a)]
             for i in ids]
    rows = data[ids]
    p = abs(clock.amplitude(rows, clock.LOW, clock.RHO*clock.LOW))**2
    plus = signs[rows["write"]-1, rows["receiver"]] > 0
    # Drop the artificial sign column created from the trigger mask.
    labels = track[ids][[f for f in track.dtype.names if f != "plus"]]
    return Panel(labels, paths, p, rows["high"], plus)


def expand(path, periods):
    """Coefficients of the triplet amplitude in slot count and leg count."""
    span = 0
    state = np.zeros((winding.SLOTS*periods+1, len(path)+1, 3), complex)
    state[0, 0] = clock.reader.RESET[:3]
    for j, (length, gate) in enumerate(path):
        layer = state[:span+1, :j+1]
        fixed = layer @ clock.AXIS
        moving = layer-fixed
        layer[:] = fixed @ gate.T
        state[length:span+length+1, 1:j+2] += moving @ gate.T
        span += length
    if span != winding.SLOTS*periods:
        raise ArithmeticError("missing appointment")
    return state[:, :, 0]/np.sqrt(2)


def select(panels, label):
    tracks = np.concatenate([r.tracks for r in panels])
    same = tracks["opening"] == tracks["closing"]
    mark = tracks["opening"]
    paths = [path for r in panels for path in r.paths]
    mask = {"all": np.ones(len(tracks), bool), "charged": same & (mark != 0),
            "single": same & (mark == 0), "vacancy": same & (mark == -1),
            "double": same & (mark == 1), "fresh": tracks["age"] == 1,
            "long": np.array([min(t for t, _ in path) >= 2 for path in paths])}[label]
    ages = tracks["age"][mask]
    ids = np.flatnonzero(mask)
    count = np.array([len(paths[i]) for i in ids])
    high = np.concatenate([r.doublet for r in panels])[mask]
    bands = []
    for age, n in np.unique(np.column_stack((ages, count)), axis=0):
        group = np.flatnonzero((ages == age) & (count == n))
        c = np.stack([expand(paths[ids[k]], age) for k in group])
        bands.append(support.Band.from_amplitudes(group, c, high[group]))
    p = np.concatenate([r.nominal for r in panels])[mask]
    signs = np.concatenate([r.signs for r in panels])[mask]
    return p, signs, count, bands


def measure(panels, label="all", steps=25):
    p, signs, count, bands = select(panels, label)
    q = support.comparison(bands, p, steps)
    w = (p-q)/(q*(1-q))
    peak, remainder = support.upper(support.polynomial(bands, w))
    cap = peak+remainder-w @ q+1.e-7*abs(w).sum()
    price = clock.RHO/2*(abs(w) @ count)
    observed = np.log(np.where(signs, p/q, (1-p)/(1-q))).sum()
    return dict(signs=len(p), groups=len(bands), raw=float(observed), support=float(cap),
                interpolation=remainder, price=float(price),
                score=float(observed-cap-ERROR*price))


def angle_error(minimum, numerator, denominator):
    """Uniform angular error in radians for the specified minimum interval."""
    with ctx.workprec(192):
        k, a = arb(minimum), arb(12)
        scale = (1+(k*a)**2).sqrt()
        if not k*numerator/denominator > 5:
            raise ValueError("exponential bound may increase")
        h = (-k*numerator/denominator).exp()
        eta = h*h+2*(k*a)**2*h
        inv = (2*scale**2*h/(1-eta))**2
        error = arb(3).log()/(2*arb.pi())*scale*(2*eta+inv)
        if not (eta < arb(1)/2 and inv < arb(1)/2 and error < arb(3)/100000):
            raise ArithmeticError("angle limit")
        return float(error.upper())


def bounds():
    with ctx.workprec(192):
        k = arb(750)
        delay = 2*(k*3/200).asinh()/k
        if not 23*delay > arb(1)/20:
            raise ArithmeticError("exchanges could fit")
        return dict(error=angle_error(750, 1, 20), consent=str(23*delay))


def calibration(key):
    info, _, _ = cf.delivery(key)
    legs, rounds = winding.plan(info)
    corners = np.array(info["faces"])
    xyz = spacing.geometry.chart(corners).xyz[corners].sum(axis=1)
    xyz /= np.linalg.norm(xyz, axis=1)[:, None]
    peer = info["neighbors"][0][0]
    chord = float(np.linalg.norm(xyz[0]-xyz[peer]))
    interval = json.loads((clock.HERE/"spacing.json").read_bytes())[key]["all"]["interval"]
    a = np.sqrt(len(legs)*6*np.sqrt(3)/(16*np.pi*9*np.array(interval)))
    if not (rounds == 23 and chord > .01 and 3 < min(a) <= max(a) < 12):
        raise ValueError("outside the timing comparison")
    return dict(peer=peer, chord=chord, rounds=rounds, radii=a.tolist())


def report():
    panels = {k: read(k) for k in KEYS}
    items = list(panels.values())
    results = {label: measure(items, label) for label in
               ("all", "charged", "single", "vacancy", "double", "fresh", "long")}
    results["without_6093"] = measure([r for k, r in panels.items() if k != "L2-6093"])
    individual = {k: measure([r]) for k, r in panels.items()}
    split = {k: {s: measure([r], s) for s in ("vacancy", "double")} for k, r in panels.items()}
    return dict(geometry=bounds(), calibration={k: calibration(k) for k in KEYS},
                samples=results, separate=individual, charge_split=split,
                separate_charges=sum(a["score"] for r in split.values() for a in r.values()),
                independent_rates=sum(row["score"] for row in individual.values()))


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
