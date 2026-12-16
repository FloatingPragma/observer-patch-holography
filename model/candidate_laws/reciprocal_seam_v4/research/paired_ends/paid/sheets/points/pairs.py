"""Exclusion on one copy vs independent offers on two copies at the observed lines."""

import json
from math import cos, pi, sqrt

import numpy as np

from ... import spatial
from ...read import Unresolved, intersects
from .. import bench
from . import GRID, Q, SIZE, T, emitter, reader as r
from .__main__ import encode, run

ERROR = 1e-24
SELECTION = {
    "one": (r.X, 0), "three": (r.XXX, 0), "y": (r.Y, 0),
    "normal": (r.ZERO, 1), "mixed": (r.X, 1), "rest": (r.ZERO, 0),
}
Z = np.array([1., 0.])
SPINS = (Z, Z[::-1], np.array([1., 1.])/sqrt(2), np.array([1., 1j])/sqrt(2))


def projected(modes, array, side, centre, change):
    """The measured work gate fixes the complete accepted subspace."""
    distance = abs(modes.energy+side*array.fee-centre)
    if np.min(abs(distance-2/GRID)) <= r.EDGE:
        raise Unresolved("The pointer can cross the gate")
    indices = np.flatnonzero(distance < 2/GRID)
    if not len(indices):
        raise Unresolved("No complete mode in the observed gate")
    angles = modes.momentum[indices]
    waves = []
    for k in angles:
        h = spatial.spatial(8, k, spatial.SLOPE)
        h[:16, 16:] *= array.coupling
        h[16:, :16] *= array.coupling
        if change == "slow":
            h -= .1*spatial.SLOPE*np.sin(k[2])*np.kron(np.diag(np.repeat([1, -1], 8)),
                                                       np.diag([1, -1]))
        elif change != "common":
            raise ValueError("Unregistered pair release")
        energy, u = np.linalg.eigh(T*h)
        keep = (side*energy > 0) & (abs(side*(energy+array.fee)-centre) < 2/GRID)
        if keep.sum() != 2:
            raise Unresolved("Unexpected signed doublet")
        waves.extend(u[:, keep].conj().T)
    return np.repeat(angles, 2, axis=0), np.asarray(waves)/(SIZE*sqrt(array.period))


def local(projector, offset, spin=None):
    k, wave = projector
    states = np.exp(-1j*(k @ offset))[:, None]*wave
    if spin is not None:
        states = states @ np.kron(np.eye(16), spin[:, None])
    return states/sqrt(states.shape[1])


def grants(projector, offset, spins=(None, None), dephase=False):
    a = local(projector, [0, 0, 0], spins[0])
    b = local(projector, offset, spins[1])
    first, second = a @ a.conj().T, b @ b.conj().T
    if dephase:
        k = projector[0]
        first *= np.all(k[:, None] == k[None, :], axis=2)
    p, q = float(first.trace().real), float(second.trace().real)
    product = p*q
    joint = product-float((first @ second).trace().real)
    if not -1e-32 <= joint <= product <= p <= 1:
        raise ArithmeticError("Invalid pair probabilities")
    return dict(first=p, second=q, independent=product, joint=max(0., joint))


def release(array, change, side, found, dephase=False):
    modes = emitter.modes(array, change)
    readings = {}
    for name, (key, level) in SELECTION.items():
        centre = r.line(found, key, level).work.mean()
        gate = projected(modes, array, side, centre, change)
        offsets = ([0, 0, 0], [512, 0, 0], [0, 0, side*array.separation])
        readings[name] = [grants(gate, d, dephase=dephase) for d in offsets]
        if name == "rest":
            readings["spin"] = [grants(gate, offsets[-1], (Z, t), dephase) for t in SPINS]
    return readings


def ratio(row):
    """Use only the two unconditional pair rates with the required absolute error."""
    a, b = row["joint"], row["independent"]
    if not 0 <= a <= b <= 1 or b <= ERROR:
        raise Unresolved("No comparison with independent attempts")
    return np.clip(r.span(a, ERROR)/r.span(b, ERROR)[::-1], 0, 1)


def fit(readings, first, third):
    fractions = []
    for name in ("one", "three"):
        squared = 3-4*ratio(readings[name][0])[::-1]
        if squared[0] <= 0 or squared[1] > 1:
            raise Unresolved("No resolved exchange fraction")
        fractions.append(np.sqrt(squared))
    one, three = fractions
    if one[0] <= three[1]:
        raise Unresolved("No ordered exchange fractions")
    width = r.shift_bound(*r.X)/one[0]+r.shift_bound(*r.XXX)/three[0]
    diff = third-first[::-1]+r.SIGNS*width
    if diff[0] <= 0:
        raise Unresolved("No resolved work difference")
    mass = diff/(1/three-1/one[::-1])
    return dict(rest=mass, fee=first-mass[::-1]/one+r.SIGNS*r.shift_bound(*r.X)/one[0])


def verify(readings, found, frame, side):
    scale = fit(readings, r.line(found, r.X).work, r.line(found, r.XXX).work)
    mass, fee = scale["rest"], scale["fee"]
    signed = r.line(found, r.ZERO).work
    checks = {}
    for name, (key, level) in SELECTION.items():
        rows = list(map(ratio, readings[name]))
        if name == "rest":
            checks[name] = [bool(a <= .5 <= b) for a, b in rows]
            continue
        i, j = key
        winding = {"mixed": -1, "normal": 1}.get(name, 0)
        p = (Q*np.dot(key, frame["shift"])+2*pi*winding)/frame["period"]
        energy = r.line(found, key, level).work-fee[::-1]
        fraction = ((mass+r.SIGNS*r.shift_bound(i, j, winding))/energy[::-1])**2
        tests = []
        for angle, row in zip((0, Q*i*512, side*p*frame["separation"]), rows, strict=True):
            pred = np.sort((3-fraction*cos(2*angle))/4)
            tests.append(bool(intersects(pred, row)))
        checks[name] = tests
    spin = [ratio(pair) for pair in readings["spin"]]
    return dict(**scale, same=ratio(readings["one"][0]), displaced=ratio(readings["one"][1]),
                spin=spin, checks=checks, price=bool(intersects(mass+fee, signed)),
                spin_pass=all(a <= v <= b for (a, b), v in zip(spin, (0, 1, .5, .5), strict=True)))


def panel(array, change, side, data):
    found, _ = r.peaks(data)
    readings = release(array, change, side, found)
    frame = r.frame(found, r.fit(found))
    result = verify(readings, found, frame, side)
    erased = release(array, change, side, found, dephase=True)
    try:
        verify(erased, found, frame, side)
    except Unresolved as exc:
        result["erased"] = str(exc)
    return dict(records=readings, report=result)


if __name__ == "__main__":
    from .__main__ import cases

    raw = run(raw=True)
    output = {}
    for label, law, action in cases():
        if label not in ("common", "weaker", "slow", "shifted"):
            continue
        rows = {name: panel(law, action, sign, raw[label][name]["data"])
                for name, sign in (("L", 1), ("R", -1))}
        output[label] = rows
    print(json.dumps(output, default=encode, allow_nan=False))
