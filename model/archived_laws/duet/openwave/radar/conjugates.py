"""Which sign took which path? Suppress all settings and signed reports."""

import gzip
from hashlib import sha256
import json
from math import log

import numpy as np

from ..calorimeter import flight
from ..frames import forecast, launch, survey
from . import forced, incidences, registration, tetrahedron


def dictionary(cal):
    # No free launch or terminal answer contributes to this calibration.
    links = forced.verify()["neighbours"]
    faces, _ = tetrahedron.surface(links)
    _, rounds, cross = incidences.oriented(links, faces)
    decoder = incidences.forecast(rounds, cross, cal)
    assigned, _, _ = incidences.solve(survey.GRAPH, rounds, cross, decoder)
    return assigned


def redact(rows):
    """Traveller at 0 first. Keep the motion log. Return the terminal answers separately."""
    holders = [0, 13]
    words = [[], []]
    for row in rows:
        kind, address, _, mask, status = row[:5]
        outcome = flight.OUT[status]
        if outcome not in ("odd", "strict"):
            continue
        assert kind == 0 and mask == 3
        pair = forecast.PAIRS[address]
        if outcome == "strict":
            assert set(holders) == set(pair) and len(row) == 9
            bit = [int(row[8 - pair.index(h)] == 4) for h in holders]
            return (words, tuple(holders)), 2 * bit[0] + bit[1]
        assert len(row) in (5, 7)
        (k,) = [i for i, h in enumerate(holders) if h in pair]
        h = holders[k]
        j = pair[1 - pair.index(h)]
        # The swap writes exactly two additional detector answers.
        moved = int(len(row) == 7)
        words[k].append((h, j, moved))
        if moved:
            holders[k] = j
    raise ValueError("Missing strict contact")


def models(prefix, types, calibration):
    """Rows indexed by response sign on launch from 0, columns by response from 13."""
    words, end = prefix
    x, y, matrix = calibration
    taps = []
    for k, word in enumerate(words):
        v = np.tile(x, (3, 1))
        for h, j, moved in word:
            s = 1 - 2 * moved
            p = types[h, j]
            a, b = matrix[s][p], matrix[-s][p]
            v = np.array([a @ v[0], b @ v[1], (a + b) @ v[2] / 2])
        turn = types[end[k], end[1 - k]]
        readings = np.array(
            [(1 + v @ (y @ matrix[t * (1 - 2 * k)][turn])) / 2 for t in (1, -1)]
        )
        assert readings.min() > -1e-10 and readings.max() < 1 + 1e-10
        readings = np.clip(readings, 0, 1)
        taps.append(np.stack((1 - readings, readings), axis=2))
    # Average over one shared strict setting, not two independent ones.
    joint = np.einsum("tai,tbj->abij", *taps).reshape(3, 3, 4) / 2
    tetrahedron.check(joint.sum(axis=2), 1)
    return joint, np.array(taps)[:, :, :, 1]


def factors(p, q0, q1, allowance=1e-8):
    """A bounded score for each of four outcomes, valid for every null mixture."""
    a, b = 0.0, 1.0
    for _ in range(48):
        m = (a + b) / 2
        q = m * q0 + (1 - m) * q1
        if np.dot(p / (q + 1e-12), q0 - q1) > 0:
            a = m
        else:
            b = m
    # Turn the approximate projection into integer weights. No reliance on
    # convergence of the optimizer or an exact extremum in floating point.
    weights = [
        int(1e9 * min(1e4, (v + 1e-12) / (w + 1e-12))) + 1
        for v, w in zip(p, q, strict=True)
    ]
    scale = 10**12
    upper = max(
        sum(
            (int((float(r) + allowance) * scale) + 2) * w
            for r, w in zip(row, weights, strict=True)
        )
        for row in (q0, q1)
    )
    return [scale * w / upper for w in weights]


def score(trials, types, cal):
    correct = ties = 0
    logs = np.zeros(4)
    successes = [0, 0]
    count = [0, 0]
    moved = held = 0
    for sign, rows, audit in trials:
        prefix, outcome = redact(rows)
        table, tags = models(prefix, types, cal)
        left, right = table[0, 1], table[1, 0]
        common = table[0, 0], table[1, 1]
        mixed = (left + right) / 2
        erased = table[2, 2]
        scales = np.array([factors(mixed, *common), factors(mixed, erased, erased)])
        logs[:2] += np.log(scales[:, outcome])
        delta = left[outcome] - right[outcome]
        estimate = 0 if abs(delta) <= 2e-8 else int(np.sign(delta))
        # Only this audit uses the true sign or actual hidden settings.
        i = int(sign < 0)
        correct += int(estimate == sign)
        ties += int(estimate == 0)
        successes[i] += int(estimate == sign)
        count[i] += 1
        actual, opposite = table[i, 1 - i], table[1 - i, i]
        logs[2] += log(factors(actual, opposite, opposite)[outcome])
        logs[3] += log(factors(actual, *common)[outcome])
        holders = prefix[1]
        final = next(row for row in rows if flight.OUT[row[4]] == "strict")
        pair = forecast.PAIRS[final[1]]
        t = int(final[2] != int(holders[0] == pair[0]))
        tetrahedron.check(
            [tags[0, t, i], tags[1, t, 1 - i]],
            [audit[1 - pair.index(h)] for h in holders],
        )
        moved += sum(m for w in prefix[0] for _, _, m in w)
        held += sum(1 - m for w in prefix[0] for _, _, m in w)
    return dict(
        pairs=len(trials),
        correct=correct,
        ties=ties,
        successes=successes,
        by_sign=count,
        log_factors=logs.tolist(),
        moves=moved,
        holds=held,
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    cal = registration.frame()
    types = dictionary(cal)
    out = []
    for path, digest in (
        (
            launch.OUT,
            "3e662e452abf572dac6dc70e327d92c79f240586d53d0a1ed287a11b2da2de09",
        ),
        (
            launch.SECOND,
            "d39d5d0c0ba30746d5ce0d83288fc4a60de966b1735636b9ec5aef5583555063",
        ),
    ):
        data = gzip.decompress(path.read_bytes())
        assert sha256(data).hexdigest() == digest
        out.append(score(json.loads(data), types, cal))
    return out


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
