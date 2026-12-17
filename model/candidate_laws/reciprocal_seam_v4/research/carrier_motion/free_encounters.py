"""Predict untouched terminal readings from measured visit histories and phases.

Every history probability is conditioned on the release label. To compare
against the free trial retain only local visits up to the requested stop,
sum the weights of extensions, then combine amplitudes for each destination.
"""

import json
from collections import defaultdict
from fractions import Fraction as F
from math import atan2, sqrt

import numpy as np

from . import contact_walk as walk
from . import meeting_source, meetings, one_colour, visit_clock
from .registration import HERE, digest

NAMES = visit_clock.NAMES


def angles(receipts):
    phi = {}
    for (a, b), (x, y) in receipts.items():
        phi[a + b] = atan2(x[3] - x[2], x[0] - x[1])
        phi[b + a] = atan2(y[2] - y[3], y[1] - y[0])
    return phi


def amplitudes(paths, phi):
    # The signed member of the measured even/odd pair is the odd one.
    # Every background-background pair acts as identity after removal
    # of the common electric phase. The other phases are local.
    combined = np.zeros(7, dtype=complex)
    ignored = np.zeros_like(combined)
    measured = np.zeros(7)
    for history, p in paths.items():
        assert history
        dest = NAMES.index(history[-1][1])
        amp = sqrt(p)
        for _, _, edge, delta in history:
            ratio = np.exp(-1j * phi[edge])
            z = (1 - ratio) / 2 if delta else (1 + ratio) / 2
            amp *= z / abs(z)
        combined[dest] += amp
        ignored[dest] += sqrt(p) * (1j ** sum(bool(row[3]) for row in history))
        measured[dest] += float(p)
    return abs(combined) ** 2, measured, abs(ignored) ** 2


def quotas(fork, stop):
    # Prefixes for matching the unobserved terminal trials. The quotas
    # name just the enrolled encounters which are part of that test.
    limits = defaultdict(int)
    for j in range(stop):
        for k in fork["layers"][j % len(fork["layers"])]:
            a, b = fork["edges"][k]
            limits[NAMES[a] + NAMES[b]] += 1
            limits[NAMES[b] + NAMES[a]] += 1
    return limits


def predict(rec, phi, index, fork):
    order = walk.programme(rec)
    rows = []
    for stop in range(4, 9):
        data = []
        limits = quotas(fork, stop)
        count = 0
        for launch in NAMES:
            paths = defaultdict(F)
            for record in rec["two"][launch]:
                den, local = record[0], record[1 + index]
                h = walk.follow(order, local, launch, 2, limits=limits)
                paths[tuple(h)] += F(1, den)
            assert sum(paths.values()) == 1
            count += len(paths)
            data.append(amplitudes(paths, phi))
        free, measured, ignore = np.stack(data).transpose(1, 0, 2)
        rows.append((count, free, measured, ignore))
    return rows


def sign_control():
    # Keep the relative crossing phase fixed. A common phase of a visit
    # involving the mark is invisible to isolated transfer probabilities.
    # At BC's second visit the alternatives contain 4 or 3 such visits.
    ids = meeting_source.FORK
    peers = meeting_source.inspect(meeting_source.read())
    machine, _, _ = meetings.bridge_trial(
        peers, [1, 2, 1, 1, 1, 1, 1], ids, meeting_source.FORK_EDGES
    )
    order = [
        next(
            k
            for k, word in enumerate(machine.words)
            if word[machine.owners.index(a)] == 2
        )
        for a in ids
    ]
    b, c = np.eye(7)[order[1:3]]
    rates = [
        float(abs(machine.evolve(5, v)[order[1]]) ** 2)
        for v in (b, c, (b + c) / sqrt(2), (b - c) / sqrt(2))
    ]
    cosine = 4 * sqrt(2) * (3 / 16 - rates[0])
    sine = sqrt(8) * (rates[2] - rates[3])
    assert abs(cosine**2 + sine**2 - 1) < 1e-12
    return {"B_C_plus_minus": rates, "phase": atan2(sine, cosine)}


def run():
    rec = visit_clock.read()
    calibration = json.loads((HERE / "visit_clock.json").read_bytes())
    phi = angles(calibration["phase_checks"])
    _, incoming = meetings.read()
    fork = incoming["fork"]
    first, second = (predict(rec, phi, bank, fork) for bank in range(2))
    # Only here compare to the external terminal readings.
    actual = one_colour.counts(fork, "terminal")
    rows = []
    for k, ((n, free, watched, naive), (m, other, backup, _)) in enumerate(
        zip(first, second, strict=True), 4
    ):
        assert n == m and abs(backup - watched).max() < 1e-12
        assert abs(free - other).max() < 1e-12
        obs = actual[k] / 64
        assert abs(free - obs).max() < 1e-12
        rows.append(
            {
                "stop": k,
                "paths": n,
                "team_error": float(abs(other - free).max()),
                "terminal_error": float(abs(free - obs).max()),
                "discrepant_with_writes": int((abs(watched - obs) > 1e-10).sum()),
                "monitoring_effect": float(abs(watched - obs).max()),
                "drop_contact_phase_error": float(abs(naive - obs).max()),
                "B_return": [float(t[1, 1]) for t in (watched, free, naive)],
                "untouched_64": np.rint(64 * free).astype(int).tolist(),
                "watched_256": np.rint(256 * watched).astype(int).tolist(),
            }
        )
        assert abs(256 * watched - np.rint(256 * watched)).max() < 1e-12
    return {
        "manifest_sha256": rec["manifest_sha256"],
        "clock_sha256": digest(HERE / "visit_clock.json"),
        "checks_sha256": digest(meetings.RECEIPT),
        "stops": rows,
        "phase_control": sign_control(),
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
