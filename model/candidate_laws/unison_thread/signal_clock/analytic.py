"""Structural test. Evaluate an analytic extension at the identity with Arb balls.

No records are generated here. The input is a pair of measured gain tables.
"""

from pathlib import Path
import json
import sys

import numpy as np
from flint import arb, ctx
from . import read, packet, return_packet
from .run import BASE, HERE, s

LEDGER = HERE / "currents.npz"
LAST = 200
CASES = {"b15": (4, 30), "b109": (4, 124), "reply": (1882, 188)}


def extract(root, path):
    if s.digest(root / "manifest.json") != packet.pin()["baseline"]:
        raise ValueError("wrong archive")
    data = packet.receive(root, BASE)
    _, _, currents, _ = packet.extract(data)
    np.savez_compressed(path, gain=currents[:LAST])


def rings(info):
    model = packet.response.reader.layout(info)
    result = [None] * model.corners
    for vs, ids, rev in model.rings:
        for v, row, flips in zip(vs, ids, rev, strict=True):
            result[v] = [
                (int(e), -1 if f else 1) for e, f in zip(row, flips, strict=True)
            ]
    return result


def centre(gains, cycles):
    # At the single analytic test point U_e = I all links stay central.
    size = gains.shape[1]
    angle = [arb(0)] * size
    electric = [arb(0)] * size
    for row in gains.tolist():
        new = [a + b for a, b in zip(electric, row, strict=True)]
        for ring in cycles:
            r = sum(angle[e] if sign == 1 else -angle[e] for e, sign in ring)
            # Imaginary trace after subtraction of the scalar trace.
            k = 12 * ((r / 3).sin() + (r / 2).sin()) / (5 * len(ring))
            for e, sign in ring:
                new[e] = new[e] - k if sign == 1 else new[e] + k
        electric = new
        angle = [a + x / 3 for a, x in zip(angle, electric, strict=True)]
        yield electric


def bound(delta, graph):
    starts = packet.first(delta != 0)
    idx = np.flatnonzero(starts)
    dist = read.dijkstra(graph, directed=False, indices=idx, unweighted=True)
    return np.min(starts[idx, None] + dist, axis=0).astype(int)


def check(base, trial, graph, cycles, probe, when):
    onset = bound(trial["diff"], graph)
    if onset[probe] != when or max(onset) > len(base):
        raise ValueError("different onset")
    last = int(max(onset))
    delta = trial["diff"][:last]
    if np.any(abs(base[:last] + delta) > 1):
        raise ValueError("non-unit transfer")
    ambiguous = []
    record = []
    for t, (x, y) in enumerate(
        zip(
            centre(base[:last], cycles),
            centre(base[:last] + delta, cycles),
            strict=True,
        ),
        1,
    ):
        for e in np.flatnonzero(onset == t):
            interval = y[e] - x[e]
            if interval.contains(0):
                ambiguous.append(int(e))
            else:
                record.append(abs(interval))
            if e == probe:
                if interval.contains(0):
                    raise ValueError("unresolved probe")
                value = interval.str(22)
    return dict(
        seam=probe,
        label=when,
        witness=value,
        last=last,
        certified=len(record),
        unresolved=sorted(ambiguous),
        smallest=min(record).str(12),
        observed_at_bound=int((trial["front"][0] == onset).sum()),
    )


def report(precision=640):
    info, _ = packet.baseline.load()
    _, graph = read.geometry(info)
    cycles = rings(info)
    with np.load(LEDGER) as f:
        base = f["gain"]
    data, _ = packet.load()
    data.update(return_packet.load()[0])
    result = dict(
        bits=precision,
        gains=s.digest(LEDGER),
        outgoing=s.digest(packet.VIEW / "hashes.json"),
        incoming=s.digest(return_packet.VIEW / "hashes.json"),
    )
    with ctx.workprec(precision):
        for k, (seam, label) in CASES.items():
            result[k] = check(base, data[k], graph, cycles, seam, label)
    return result


if __name__ == "__main__":
    if len(sys.argv) > 1:
        extract(*map(Path, sys.argv[1:]))
    else:
        print(json.dumps(report(), indent=1))
