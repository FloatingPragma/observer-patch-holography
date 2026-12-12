"""Bring the charge to zero initial current for the entire reference input."""

from itertools import combinations
import json
from math import atan2, cos, pi, sin, sqrt

import numpy as np
from scipy.linalg import polar

from . import weak_transit as t

SEED = 79044661258161
Q = np.array([0, 1, 1, 2])
PAIRS = tuple(combinations(range(4), 2))


def calibrate(rng, x, chance):
    """Copies for slot probabilities and two interference signs per slot pair."""
    records = []
    for rows in [abs(x)**2]+[
        abs(np.stack(((x[i]+phase*x[j])/sqrt(2), (x[i]-phase*x[j])/sqrt(2),
                      *[x[k] for k in range(4) if k not in (i, j)])))**2
        for i, j in PAIRS for phase in (1, 1j)
    ]:
        n = int(rng.binomial(t.TRIALS, chance))
        records.append([t.TRIALS-n, *rng.multinomial(n, rows.sum(axis=1)).tolist()])
    return records


def support(records):
    """Use only the four slot reports. Do not interrogate the reference."""
    z = np.asarray(records)[:, 1:]
    z = z/z.sum(axis=1, keepdims=True)
    rho = np.diag(z[0]).astype(complex)
    signs = (z[1:, 0]-z[1:, 1]).reshape(-1, 2)
    for (i, j), (a, b) in zip(PAIRS, signs, strict=True):
        rho[i, j] = (a+1j*b)/2
        rho[j, i] = rho[i, j].conjugate()
    d, v = np.linalg.eigh(rho)
    if d[2] <= .01 or np.max(abs(d[:2])) >= .01:
        raise ValueError("Unresolved two-column support")
    delta = 4*t.error(min(sum(row[1:]) for row in records))/d[2]
    if delta >= 1:
        raise ValueError("Insufficient calibration counts")
    return v[:, 2:]@v[:, 2:].conj().T, float(delta)


def envelope(records):
    """Sharp inertia range for a common initial turn followed by arm mixing."""
    p, delta = support(records)
    axes = [np.kron(np.eye(2), s) for s in t.u.PAULI]
    h = np.array([np.vdot(a, p).real for a in axes])
    w = np.array([[np.trace(p@a@p@b).real/2 for b in axes] for a in axes])
    # A scalar compression along any axis could bypass the trace condition.
    gap = np.linalg.eigvalsh(w-np.outer(h, h)/4)[0]-8*delta
    length = np.linalg.norm(h)
    if gap <= 0 or length <= 4*delta:
        return dict(resolved=False)
    plane = np.linalg.svd(h[None, :])[2][1:]
    values = np.linalg.eigvalsh(plane@w@plane.T)
    radius = 4*delta*(1+1/length)
    if values[-1]+radius >= 1:
        return dict(resolved=False)
    limits = [[2/sqrt(1-max(0., v+sign*radius)) for sign in (-1, 1)] for v in values]
    return dict(resolved=True, endpoints=limits, gap=float(gap), projector_error=delta,
                extreme_overlap=t.interval(abs(p[0, 3]), delta))


def align(p, azimuth):
    """Balance the trace over the two input directions, then align the two arms."""
    x, y, z = t.u.PAULI
    reduced = np.trace(p.reshape(2, 2, 2, 2), axis1=0, axis2=2)
    axis = cos(azimuth)*x+sin(azimuth)*y
    tangent = cos(azimuth)*y-sin(azimuth)*x
    angle = atan2(-np.vdot(z, reduced).real, np.vdot(tangent, reduced).real)
    if abs(angle) > pi/2:
        angle -= np.sign(angle)*pi
    first = np.kron(np.eye(2), cos(angle/2)*np.eye(2)-1j*sin(angle/2)*axis)
    rotated = first@p@first.conj().T
    block = rotated[::2, 1::2]
    unitary, positive = polar(block)
    if np.linalg.eigvalsh(positive)[0] < .01:
        raise ValueError("Missing second direction")
    last = np.eye(4, dtype=complex)
    last[1::2, 1::2] = unitary
    return last@first, float(angle), float(np.trace(positive).real/2)


def current(rng, x, chance):
    """Bound the maximal normalized current for any postselection by R."""
    records = []
    for axis in t.u.PAULI:
        probabilities = []
        for r in (-1, 1):
            for s in (-1, 1):
                y = (np.eye(4)+s*t.CURRENT)@x@(np.eye(2)+r*axis)/4
                probabilities.append(np.linalg.norm(y)**2)
        n = int(rng.binomial(t.TRIALS, chance))
        records.append([t.TRIALS-n, *rng.multinomial(n, probabilities).tolist()])
    return dict(records=records, maximum=current_limit(records))


def current_limit(records):
    a = np.asarray(records)[:, 1:]
    counts = a.sum(axis=1)
    z = a/counts[:, None]
    e = t.error(min(counts))
    polarization = np.linalg.norm(z@[-1, -1, 1, 1])+sqrt(3)*e
    if polarization >= 1:
        raise ValueError("Unresolved reference direction")
    scalar = abs(z[0]@[-1, 1, -1, 1])+e
    vector = np.linalg.norm(z@[1, -1, -1, 1])+sqrt(3)*e
    return float((scalar+vector)/(2*(1-polarization)))


def impulses(rng, x, chance):
    """Charge kicks on independent copies. Measure both work and velocity."""
    rows = []
    for angle in (-pi/3, 0, pi/3):
        y = np.exp(1j*angle*Q)[:, None]*x
        rows.append([t.tally(rng, chance, np.vdot(y, op@y).real)
                     for op in (t.PARITY, t.CURRENT)])
    parity, speed = [[t.decode(pair[j])/2 for pair in rows] for j in (0, 1)]
    work = t.linear(np.array([-.5, 1., -.5]), parity)/(1-cos(pi/3))
    recoil = t.linear(np.array([-1., 0, 1.]), speed)/(2*sin(pi/3))
    return dict(records=rows, work=t.interval(*work), recoil=t.interval(*recoil))


def run():
    b = t.u.book()
    incoming, back, spin = t.release(b)
    chance = float(np.linalg.norm(incoming)**2)
    x = incoming/sqrt(chance)
    rng = np.random.default_rng(SEED)
    calibration = calibrate(rng, x, chance)
    p, _ = support(calibration)
    runs = []
    for i, phi in enumerate((pi/6, pi/4)):
        v, angle, prediction = align(p, phi)
        y = v@x
        # The undo follows the second flag, never a choice of spin setting.
        force = t.report(b, v@incoming, back@v.conj().T, spin, seed=SEED+1+i)
        runs.append(dict(azimuth=phi, turn=angle, expected=prediction,
                         rest=current(rng, y, chance), impulse=impulses(rng, y, chance),
                         force=force))
    return dict(seed=SEED, trials=t.TRIALS, calibration=calibration,
                envelope=envelope(calibration), runs=runs)


def counts(result):
    """Integer observations only, grouped by the two azimuths and gains."""
    out = dict(seed=result["seed"], trials=result["trials"], calibration=result["calibration"])

    def measured(row):
        ends = [{key: z[key] for key in ("rejected", "failed", "counts")}
                for z in row["terminals"]]
        return dict(counts=row["counts"], position=row["position"], terminals=ends)

    for name, run in zip(("sixth", "quarter"), result["runs"], strict=True):
        f = run["force"]
        out[name] = dict(seed=f["seed"], current=run["rest"]["records"],
                         impulses=run["impulse"]["records"], parity=f["tomography"]["counts"],
                         marked=measured(f["marked"]), unequal=f["unequal"]["counts"])
        for gain in ("unit", "half"):
            out[name][gain] = dict(clock=f[gain]["clock"], banks=[
                [measured(row) for row in bank] for bank in f[gain]["banks"]
            ])
    return out


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--counts", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.counts:
        result = counts(result)
    print(json.dumps(result, allow_nan=False, indent=2))
