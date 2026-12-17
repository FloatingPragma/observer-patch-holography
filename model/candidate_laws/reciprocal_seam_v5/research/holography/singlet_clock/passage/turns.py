"""Bound the turn number from local reference counts. No target count enters the inverse."""

import json

import numpy as np
from scipy.special import betaincinv

from . import pair, transfer, witness

LOG = np.log(4*1024/.005)


def read(row, layout):
    z, _, hits = witness.read(row)
    v, n = z[layout::2], hits[layout::2]
    error = np.sqrt(4*LOG/n)+1e-8
    if np.min(abs(v)-error) <= 0:
        raise ValueError("A phase is unresolved")
    return v, np.arcsin(error/abs(v)), n


def calibrate(start, one, long, delay):
    """Use the short reading to disambiguate turns of the reference."""
    z, radius, _ = start
    first = np.angle(one[0]*z.conj())
    err = radius+one[1]
    eps = radius+long[1]
    if np.any(delay*err+eps >= np.pi):
        raise ValueError("The reference may have made another turn")
    extra = np.angle(long[0]*z.conj()*np.exp(-1j*delay*first))
    if np.any(abs(extra) > delay*err+eps):
        raise ValueError("Incompatible reference readings")
    d = first+extra/delay
    lower, upper = max(d-eps/delay), min(d+eps/delay)
    if lower > upper:
        raise ValueError("No common reference increment")
    return (lower+upper)/2, (upper-lower)/2


def select(start, step, flight, calibration=1):
    """Pool independent preparations with positive unknown amplitudes at a common shift."""
    z, uncertainty, _ = start
    y, _, hits = flight
    norm = hits.sum()
    mean = np.sum(hits*y*z.conj()/abs(z))/norm
    radius = np.sqrt(4*LOG/norm)+1e-8
    if abs(mean) <= radius:
        raise ValueError("No common signal resolved")
    err = max(uncertainty)+np.arcsin(radius/abs(mean))+1e-10
    counts = np.arange(1025)
    delta, width = step
    difference = np.angle(mean*calibration*np.exp(-1j*counts*delta))
    return set(np.flatnonzero(abs(difference) <= err+counts*width))


def transmissions(offset):
    """Bounds from adjacent Collider columns. No assumed mixture of the two orders."""
    columns = transfer.table()
    result = []
    for a, b in ((1, 5), (5, 1)):
        middle = offset if b == 5 else offset-4
        first = columns[9+offset-3, b, 4]
        second = columns[9+middle, a, 4]
        result.append((abs(first[1]*second[1])**2, abs(first[0])**2))
    return np.array(result)


def efficiency(row, layout):
    """Simultaneous exact binomial intervals for each case's two-sign probability."""
    n = row["n"]
    hits = np.asarray(row["counts"])[layout::2, :-1].sum(axis=1)
    if np.any(hits <= 0) or np.any(hits >= n):
        raise ValueError("Unresolved efficiency")
    tail = .005/(2*400)
    return (betaincinv(hits, n-hits+1, tail)-1e-9,
            betaincinv(hits+1, n-hits, 1-tail)+1e-9)


def identify(reference, row, layout, weights):
    """Infer the travel and stay counts from attenuation alone."""
    a, b = efficiency(reference, layout)
    c, d = efficiency(row, layout)
    keep = []
    for m in range(1, 10):
        for held in (0, 1):
            rates = weights[:, 0]**m*weights[:, 1]**held
            if np.all(c/b <= max(rates)) and np.all(d/a >= min(rates)):
                keep.append((m, held))
    if len(keep) != 1:
        raise ValueError(f"Unresolved exposure: {keep}")
    return keep[0]


def compare():
    def records(name):
        return json.loads((transfer.HERE / (name+".json")).read_bytes())

    references = records("reference")
    send = records("pair")["runs"]
    local = records("ranges")["runs"]
    long, withheld = references["waits"]
    if long != 1024:
        raise ValueError("Wrong length calibration")
    for layout in range(2):
        groups = []
        for o, data in enumerate(send):
            start = read(data["near"], layout)
            step = calibrate(start, read(data["extra"], layout),
                             read(references["runs"][o][0], layout), long)
            check = select(start, step, read(references["runs"][o][1], layout))
            if check != {withheld}:
                raise ValueError(f"Holdout unresolved on offset {o}: {check}")
            result = {}
            for raw in [*local[o], data["far"]]:
                m, held = identify(data["near"], raw, layout, transmissions(o))
                calibration = 1
                if held:
                    k = pair.stay(o)
                    calibration = k[1]*k[0].conj()
                if m in result:
                    raise ValueError("Duplicate inferred distance")
                result[m] = select(start, step, read(raw, layout), calibration)
            groups.append([result[m] for m in sorted(result)])
        yield groups


def reconstruct(groups, waits):
    """Only per-setting candidate sets and locally reported neutral spans enter."""
    for m, (a, b) in enumerate(zip(*groups, strict=True), 1):
        joint = a & b
        if len(joint) != 1:
            raise ValueError(f"Unresolved phase count: {joint}")
        if len(waits[m]) != m:
            raise ValueError("Missing neutral interval")
        yield int(next(iter(joint)))-sum(waits[m])


if __name__ == "__main__":
    for groups in compare():
        for a, b in zip(*groups, strict=True):
            print(sorted(map(int, a)), sorted(map(int, b)), sorted(map(int, a & b)))
