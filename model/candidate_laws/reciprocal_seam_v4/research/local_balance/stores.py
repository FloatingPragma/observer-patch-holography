"""Read the two stores, keeping all four joint answers and the switch work."""

from math import sin, sqrt

import numpy as np

from ..turning_scale import battery, frame as f
from ..two_lane import counts, guide, identity, reader
from . import handoff, portal


def table(rng, outcomes):
    return rng.multinomial(counts.TRIALS, outcomes).tolist()


def meter(rng, bank, pair):
    def record(w):
        high = bank+(-1)**bank*w[1, 1].real
        edges = []
        for i in range(2):
            v = np.diff(np.eye(3), axis=0)[i]/sqrt(2)
            p, q = (abs(v @ u)**2 for u in battery.MODES[:2])
            edges.append(counts.draw(rng, (1-high)*p+high*q))
        choices = [np.array([1., s])/sqrt(2) for s in (1, -1)]
        return dict(edges=edges, contact=[counts.draw(rng, (v @ w @ v).real) for v in choices])
    return [record(w) for w in pair]


def probe(rng, w):
    n = w[1, 1].real
    contrast = sin(identity.DELAY*(identity.sense(f.Q)-identity.sense(0)))
    faces = [guide.loop(face, f.Q).real for face in guide.triangles()]
    return dict(occupancy=counts.draw(rng, n), field=[counts.draw(rng, (1+n*contrast)/2)],
                faces=[counts.draw(rng, 1+n*(v-1)/2) for v in faces])


def sample(filled, rng):
    records, phase = [], []
    for bank, line in portal.PORTS:
        for t in (1, 7, 26):
            outcomes, (left, right) = handoff.transfer(filled, bank, line, line, t)
            perpendicular = handoff.transfer(filled, bank, line, 1-line, t)[0]
            records.append(dict(bank=bank, line=line, delay=t, calibration=counts.calibrate(rng),
                                joint=table(rng, outcomes), perpendicular=table(rng, perpendicular),
                                blank=counts.draw(rng, handoff.blank(filled, bank, line, t)),
                                left=meter(rng, bank, left), right=meter(rng, bank, right),
                                probe=[probe(rng, w) for w in right]))
    for bank in (0, 1):
        coherent = handoff.transfer(filled, bank, 2, 2, 7)[0]
        mixed = np.mean([handoff.transfer(filled, bank, i, 2, 7)[0] for i in (0, 1)], axis=0)
        phase.append(dict(bank=bank, coherent=table(rng, coherent), copied=table(rng, mixed)))
    return dict(trials=records, phase=phase)


def account(gain, meters):
    def difference(x, y):
        return counts.difference(counts.bounds(x), counts.bounds(y))
    first, last = meters
    drop = reader.plus(*(difference(x, y) for x, y in zip(first["edges"], last["edges"], strict=True)))
    a, b = [difference(*row["contact"]) for row in meters]
    change = counts.difference(b, a)
    return dict(tag=reader.times(gain, drop),
                switch=reader.times(gain, [x/handoff.DIVISOR for x in change]))


def joint(hits):
    if len(hits) != 4 or sum(hits) != counts.TRIALS:
        raise ValueError("Incomplete paired reports")
    return [counts.bounds(i) for i in hits]


def read(record):
    scale = counts.scales(**record["calibration"])
    gain = scale["gain"]
    left, right = [account(gain, record[name]) for name in ("left", "right")]
    mean = reader.plus(left["tag"], left["switch"])
    residual = reader.plus(mean, right["tag"], right["switch"])
    reports = joint(record["joint"])
    admitted = counts.bounds(sum(record["joint"][:2]))
    # Conditioning changes the active density by at most one column.
    allowance = (1-admitted[0])*7*gain[1]/2
    accepted = reader.plus(mean, [-allowance, allowance])
    return dict(bank=record["bank"], line=record["line"], delay=record["delay"],
                left=left, right=right, admitted=admitted, accepted=accepted,
                per_launch=counts.ratio(mean, admitted), residual=residual, outcomes=reports,
                blank=counts.bounds(record["blank"]),
                perpendicular=joint(record["perpendicular"])[0],
                recovered=identity.read(record["probe"], scale["unit"]))


def report(raw):
    return dict(trials=[read(x) for x in raw["trials"]],
                phase=[dict(bank=x["bank"], coherent=joint(x["coherent"])[0],
                            copied=joint(x["copied"])[0]) for x in raw["phase"]])
