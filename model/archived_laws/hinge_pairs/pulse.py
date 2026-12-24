"""Forward and reversed pulses with a rotated reference on the same sphere."""

import json
from fractions import Fraction as Q
import numpy as np

from ..hinge import law
from ..hinge.screen import Screen
from ..hinge.three_regions import rotation
from ..hinge.packet_clock.propagation import distance, toggle
from ..hinge_corners.kernel import prepared, contacts
from ..hinge_corners.read import calibrate, recover
from .kernel import release
from .rates import exterior, opening_counts, ratio, turn

SEED = 14130251
PATH = (193, 204, 198, 199, 196, 240, 216, 219, 217, 222, 210, 211, 208, 656)
SIDES = (258, 207, 265, 197, 264, 243, 292, 218, 294, 223, 289, 209, 288, 659)
MASKS = ((), (5,), (6,), (5, 6), (4, 6), (5, 7))


def lane(s, h, g):
    return s.across[h].tolist().index(g)


def setup(s):
    home, p = rotation(s)
    slots = np.stack([np.arange(3 * s.n_homes).reshape(-1, 3), p, p.ravel()[p]])
    a, b = PATH[0], PATH[-1]
    da, db = distance(s, a), distance(s, b)
    if db[a] != 13 or set(np.flatnonzero(da + db == 13)) != set(PATH):
        raise ValueError("Nonunique route")
    counts = np.zeros(s.n_homes, dtype=int)
    counts[a] = 1
    for _ in range(14):
        counts = counts[s.across].sum(axis=1)
    if counts[b] or min(da[home[a]], da[home[b]], db[home[a]], db[home[b]]) <= 15:
        raise ValueError("An extra path may reach a receiver")
    return slots


def prepare(s, slots, base, mask, emit):
    op = base.copy()
    for pos in (0, *mask, 13):
        for copy in slots:
            a, b = copy[[PATH[pos], SIDES[pos]], 0] // 3
            op = toggle(s, op, a, lane(s, a, b))
    if emit:
        for i, h in enumerate((PATH[0], PATH[-1])):
            op = toggle(s, op, slots[i, h, 0] // 3, range(3))
    return op


def predict(s, route, early, gain):
    # Only the reference region and calibration enter this calculation.
    if len(early) != 9:
        raise ValueError("Nine external deliveries required")
    # Redact all but the reference path and two layers of replies.
    keep = set(route)
    for _ in range(2):
        keep.update(s.across[list(keep)].ravel())
    early = early.copy()
    early[:, [h for h in range(s.n_homes) if h not in keep]] = 0
    # Mean recovery needs three returns only at the path and its neighbours.
    peer, corner, back = [v[:, :, :3] for v in contacts(s, False)]
    reply = early[:, peer, corner, back]
    z = (np.sign(reply[0]) * reply[1:] + gain * early[:-1])[:, :, :, 0] // (2 * gain)
    total = z.sum(axis=2, keepdims=True)
    send = exterior(s, early[0])
    incident = np.stack([send(v)[route, 0] for v in total[1:-1]])
    r = ratio((total[2:, route, 0] - gain**2 * total[:-2, route, 0]), incident)
    if None in r:
        raise ValueError("Unidentified path coefficient")
    weights = [Q(v, gain) for v in r]
    peer, corner, back = contacts(s, False)
    h = route[0]
    q = abs(early[0, peer[h, :, 0], corner[h, :, 0], back[h, :, 0]]) // gain
    amplitude = q * Q(1, 2)
    for i, (h, g) in enumerate(zip(route, route[1:]), 1):
        k = lane(s, g, h)
        amplitude = amplitude[corner[g, :, k]] * np.sign(early[0, g, :, k]) * weights[i]
    coefficient = sum((-1) ** i * w for i, w in enumerate(reversed(weights)))
    return amplitude, coefficient


def observe(s, slots, b):
    gain = calibrate(s, b[:2], False)
    ref = slots[2, :, 0] // 3
    path = ref[list(PATH)]
    predictions = [predict(s, route, b[:9], gain) for route in (path, path[::-1])]
    z = recover(s, b, False).reshape(14, -1)
    readings = []
    for arm, (a, c) in enumerate(predictions):
        h = PATH[-1] if arm == 0 else PATH[0]
        contrast = z[:, slots[2, h]] - z[:, slots[arm, h]]
        expected = np.zeros_like(contrast)
        expected[12] = 2 * gain**13 * a
        expected[13] = 2 * gain**14 * c * turn(a)
        if np.any(contrast):
            if not np.array_equal(contrast, expected):
                raise ValueError("Wrong predicted amplitude or rotation")
            m, n = [
                x * Q(1, 2 * gain**t)
                for x, t in zip(contrast[12:], (13, 14), strict=True)
            ]
            index = next(i for i, v in enumerate(turn(m)) if v)
            measured = n[index] / turn(m)[index]
            readings.append(dict(prompt=list(map(str, m)), twist=str(measured)))
        else:
            readings.append(None)
    marks = opening_counts(s, b[0], gain)
    for copy in slots:
        r = marks[copy[list(PATH), 0] // 3]
        if not np.array_equal(r, marks[path]):
            raise ValueError("Marks disagree")
    return np.flatnonzero(marks[path]).tolist(), readings


def survey(control=False):
    s = Screen(3)
    slots = setup(s)

    def run(op, length):
        return prepared(s, op, length)[1:] if control else release(s, op, length)

    b, digest = run(law.opening(s, SEED), 1)
    first = -np.sign(b[0, :, 0, :]).astype(np.int8)
    base = np.prod(first.ravel()[slots], axis=0, dtype=np.int8)
    out = []
    for mask, emit in [*((x, True) for x in MASKS), ((5,), False)]:
        op = prepare(s, slots, base, mask, emit)
        b, sha = run(op, 15)
        marks, profiles = observe(s, slots, b)
        assert marks == [0, *mask, 13] and all(
            (v is not None) == emit for v in profiles
        )
        out.append(dict(marks=marks, sha256=sha, profiles=profiles))
    return dict(control=control, seed=SEED, pilot=digest, runs=out)


if __name__ == "__main__":
    import sys

    print(json.dumps(survey("--control" in sys.argv), indent=2))
