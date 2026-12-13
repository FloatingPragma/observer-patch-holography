"""Joint delivery work, current and signed labels on the Level 202 two-face aperture."""

import json
from math import cos, log, pi, sin, sqrt

import numpy as np

from . import label_clock as clock

reg = clock.reg
SHOTS = 2**25
KICK = pi/3
# Only the receiver half is cycled in the two calibration controls.
PANELS = ((0, 0), (1, 0), (3, 0), (36, 0), (0, 1), (0, -1))
SCORES = 6+len(PANELS)*3*2*3*3
EPS = sqrt(log(2*SCORES/.01)/(2*SHOTS))+1e-10


def aperture():
    data, _, fields, c, ops, delivery, pilots, cfg = clock.source()
    if data["words"]["deliver"] != [[0, 1], [2, 3], [4, 5]]:
        raise ValueError("The half exchange requires the three disjoint deliveries")
    left = [p["base"] for p in data["checks"]["charged"]]
    right = [data["checks"]["charged"][(i-1) % 3]["after_cycle_and_delivery"] for i in range(3)]
    reg.check(reg.compare(right, data, data["words"]["deliver"], left), delivery.T)
    return clock.spectrum(c, fields), ops, pilots, cfg["cable_orders"]


def probabilities(gram, ops, turn, phase):
    """First port, exchange sign, last port. Trace out all residual field outcomes."""
    # The registered positive cycle has eigenvalue exp(2 pi i k/3).
    r = np.roll(reg.I, turn, axis=0)
    split = np.vstack((reg.I, r))/sqrt(2)
    j = np.empty((2, 3, 3))
    for a, first in enumerate(ops[0]):
        v = split@first
        rho = (v@v.conj().T)*gram/3
        for sign, sigma in enumerate((1, -1)):
            mix = np.hstack((reg.I, sigma*np.exp(1j*phase)*reg.I))/sqrt(2)
            observed = mix@rho@mix.conj().T
            for b, last in enumerate(ops[1]):
                j[sign, a, b] = np.trace(last@observed@last.conj().T).real
    if j.min() < -1e-12 or abs(j.sum()-1) > 1e-12:
        raise ArithmeticError("Lost port, arm or field outcomes")
    return j.clip(0, 1)


def decode(pilot, counts):
    """Recover unconditional and retained-label scores without conditioning on a cable."""
    if (pilot.shape != (2, 3) or counts.shape != (2, 3, 3) or
            any(a.dtype.kind not in "iu" or a.min() < 0 or a.max() > SHOTS
                for a in (pilot, counts)) or counts.sum() != SHOTS
            or np.any(pilot.sum(axis=1) != SHOTS)):
        raise ValueError("Incomplete records")
    if np.min(np.diff(np.sort(pilot/SHOTS))) <= 2*EPS:
        raise ValueError("Unresolved cable order")
    (i, p), (h, q) = map(reg.read, pilot/SHOTS)
    table = counts[:, i][:, :, h]/SHOTS

    def mean(selector, signed=True):
        w = 3*np.linalg.solve(p, selector)@np.linalg.inv(q.T)
        scores = np.stack((w, -w if signed else w))
        x = float(np.sum(scores*table))
        error = float(3*EPS*np.ptp(scores))
        return x, error

    values = []
    for k in range(3):
        keep = np.outer(reg.I[k], reg.I[k])
        a, b = mean(keep, False)
        x, y = mean(keep)
        if a <= b:
            raise ValueError("Inconclusive retention")
        fraction = x/a
        values.append([mean(np.outer(reg.I[k], np.ones(3))), (a, b),
                       (fraction, (y+abs(fraction)*b)/(a-b))])
    return np.array(values)

def run():
    spectrum, ops, pilots, wires = aperture()
    rng = np.random.default_rng(reg.SEED+2)
    bypass = np.array([rng.multinomial(SHOTS, p[w]) for p, w in zip(pilots, wires, strict=True)])
    records = []
    for n, turn in PANELS:
        _, gram = clock.wait(*spectrum, n)
        reads, raw = [], []
        for ref in (0., -pi/2):
            sub = []
            for kick in (-KICK, 0., KICK):
                prob = probabilities(gram, ops, turn, ref+kick)
                sample = rng.multinomial(SHOTS, prob[:, wires[0]][:, :, wires[1]].ravel())
                data = sample.reshape(2, 3, 3)
                raw.append(data.tolist())
                sub.append(decode(bypass, data))
            reads.append(np.array(sub))
        # Readout axes are kick, input tag, observable, estimate / radius.
        work, flow = reads
        # The retention column is a probability, not an energy or velocity.
        def signed_sum(scores, weights):
            entries = scores[:, :, [0, 2]]
            mean = np.tensordot(weights, entries[..., 0], axes=1)
            error = np.tensordot(np.abs(weights), entries[..., 1], axes=1)
            return np.stack((mean, error), axis=-1).tolist()

        records.append(dict(wait=n, turn=turn, counts=raw, retention=work[1, :, 1].tolist(),
                            initial_current=signed_sum(flow, [0., .5, 0.]),
                            work=signed_sum(work, [-.25, .5, -.25]),
                            inverse=signed_sum(flow, np.array([-1., 0., 1.])/(4*sin(KICK)))))
    return dict(pilot_counts=bypass.tolist(), shots=SHOTS, panels=records)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False))
