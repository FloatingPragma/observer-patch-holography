"""Price, clocks and work up to the first departure in the earlier free experiment."""

import gzip
from hashlib import sha256
import json
from math import exp, log, pi

import numpy as np

from ... import candidate as law
from ..calorimeter.flight import KINDS, OUT
from . import displaced, two_bits


def turn_table(sim):
    return {
        (i, b): law.pulse(
            int(sim.mesh.port[i]), (2 * b - 1) * (1 if h[0] == 3 else -1) * pi / 6
        )[:3, :3]
        for i, h in enumerate(sim.mesh.pair)
        if 3 in h
        for b in (0, 1)
    }


def likelihood(frame, turns, suffix):
    # Compare D with an initially ground triplet. Only the pre-rotation
    # filters at 3 and the final work reading of that single differ.
    q = 6.0
    ray = np.array([1, 0, 0], complex)
    ell = 0.0
    extra = 0.0
    for kind, i, bit, mask, status, work in suffix:
        actors = frame.actors(law.Opportunity(KINDS[kind], i, bit))
        if 3 not in actors:
            continue
        ready = bool(mask & (1 << actors.index(3)))
        assert 3 <= q <= 9
        prices = np.array([q, q - 1, q - 1])
        h = exp((law.GAMMA - q) / 16)
        if ready:
            ray *= np.exp((-0.5 + 1j) * prices / 16)
        else:
            ray *= np.sqrt(1 - np.exp(-prices / 16))
        size = np.linalg.norm(ray)
        ell += log(h if ready else 1 - h) - 2 * log(size)
        ray /= size
        result = OUT[status]
        if result == "transferred":
            q += -0.5 if actors[bit] == 3 else 0.5
        if result == "released" and actors[bit] == 3:
            assert kind == 1 and i == 0
            q += 1
        if result in ("quiet", "odd"):
            ray = turns[i, bit] @ ray
        if work is not None:
            assert actors == (3, 8) and result == "odd"
            t = {0: abs(ray[0]) ** 2, 1: abs(ray[1]) ** 2 + abs(ray[2]) ** 2, 3: 0}[
                work
            ]
            extra = log((2 + 9 * (work == 3)) / (2 + 9 * t))
    return ell, ell + extra


def verify():
    data = gzip.decompress(displaced.ARCHIVE.read_bytes())
    assert sha256(data).hexdigest() == displaced.DIGEST
    frame = displaced.opening()
    turns = turn_table(frame)
    assert law.STRENGTH == 0.6
    counts = np.zeros(4, int)
    ties = 0
    min_margin = 1.0
    for trial, rows in enumerate(json.loads(data)):
        n = next(i for i, r in enumerate(rows) if OUT[r[4]] == "strict")
        sealed = [(*r[:5], r[5] if len(r) > 5 else None) for r in rows[n + 1 :]]
        clock, score = likelihood(frame, turns, sealed)
        if abs(score) < 1e-10:
            assert score == 0
            ties += 1
        else:
            min_margin = min(min_margin, abs(score))
        first = rows[-1]
        edge = tuple(frame.mesh.pair[first[1]]) if first[0] == 0 else ()
        phase = edge == (3, 8) and len(first) == 7 and first[6] == 4
        work = edge == (3, 8) and len(first) == 7 and first[5] == 3
        target = two_bits.bit(displaced.draw(trial, 0, 4), displaced.draw(trial, 1, 2))
        counts += np.array([clock >= 0, work, score >= 0, phase]) == target
    assert trial + 1 == displaced.N
    return dict(
        clock=int(counts[0]),
        work=int(counts[1]),
        both=int(counts[2]),
        phase=int(counts[3]),
        ties=ties,
        margin=float(min_margin),
    )


if __name__ == "__main__":
    print(json.dumps(verify()))
