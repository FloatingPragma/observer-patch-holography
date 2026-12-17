"""Calibrate active pair encounters from local colour tests on the fork.

The frame lottery is run once per release and shared by its seven holders.
Signed pass tests and phase controls are on fresh copies at the named visit.
The modular reference uses the pooled preparations before launch is disclosed.
"""

import json
from fractions import Fraction as F
from math import atan2, log

import numpy as np

from . import flight, meeting_source, meetings
from .registration import HERE, digest

FILE = HERE / "encounters.json"
NAMES = "ABCDEFG"
SWAP = np.eye(9).reshape(3, 3, 9).transpose(1, 0, 2).reshape(9, 9)
EVEN, ODD = (np.eye(9) + SWAP) / 2, (np.eye(9) - SWAP) / 2


def read():
    rec = json.loads(FILE.read_bytes())
    archive = meeting_source.read()
    assert rec["registration_sha256"] == digest(meeting_source.FILE)
    assert rec["manifest_sha256"] == archive["manifest_sha256"]
    assert list(rec["sites"].values()) == archive["fork"]
    links = meeting_source.inspect(archive)
    for a, program in rec["local_program"].items():
        for priority, b, p in program:
            left, right = rec["sites"][a], rec["sites"][b]
            u, _, rank = links[left][right]
            assert u == p and rank == priority
        assert program == sorted(program)
    return rec


def entries(rec):
    # Joint frequencies at either end just before a visit. No simulated
    # launch location or site readout after the visit enters the estimate.
    program = rec["local_program"]
    result = {}
    for a, targets in program.items():
        for i, (_, b, _) in enumerate(targets):
            if a > b:
                continue
            j = next(r for r, (_, name, _) in enumerate(program[b]) if name == a)
            for sweep in (0, 1):
                counts = [F(0)] * 4
                for trials in rec["two"].values():
                    for den, first, second in trials:
                        local = first | second
                        l = int(local[a][i + sweep * len(targets)])
                        r = int(local[b][j + sweep * len(program[b])])
                        counts[2 * l + r] += F(1, 7 * den)
                assert sum(counts) == 1 and counts[3] == 0
                result[a + b + str(sweep + 1)] = counts[:3]
    return result


def instruments():
    p = flight.spectrum()
    b = np.stack([p, p.conj(), np.eye(3) - p - p.conj()], axis=1)
    assert abs(np.einsum("aijk,alkj->ail", b, b) - np.eye(3)).max() < 1e-12
    # Settings 0..11 are extremal. Settings 12..23 test the zero sign.
    return b, np.concatenate((p, b[:, 2]))


def simultaneous(counts, w):
    # Local detection probabilities of 24 filters at each end, conditional
    # on background or mark at that end. Conditional on the background,
    # the private marked answer is fair on the other two modes.
    frame, filters = instruments()
    choices = np.array([(1 - w) / 2, (1 - w) / 2, w])
    background = np.einsum("pij,abji->abp", filters, frame).real
    mark = (1 - background) / 2
    weights = np.array([float(t) for t in counts])
    result = np.zeros((24, 24))
    for rate, l, r in zip(
        weights,
        (background, background, mark),
        (background, mark, background),
        strict=True,
    ):
        result += rate * np.einsum("abp,abq,b->pq", l, r, choices) / 12
    return result


def infer(joint):
    # Invert only pass/pass probabilities of the original extremal filters.
    # The 12 zero-sign settings are an independent check at both ends.
    _, p = instruments()
    tests = np.einsum("pij,qkl->pqikjl", p, p).reshape(24, 24, 9, 9)
    rows = tests[:12, :12].swapaxes(-1, -2).reshape(144, 81)
    response = np.linalg.pinv(rows)
    rho = (response @ joint[:12, :12].ravel()).reshape(9, 9)
    assert abs(rho - rho.conj().T).max() < 1e-11
    assert np.linalg.eigvalsh(rho).min() > 1e-6
    assert abs(np.trace(rho) - 1) < 1e-11
    prediction = np.einsum("abij,ji->ab", tests, rho).real
    return (
        rho,
        float(abs(prediction - joint).max()),
        float(np.linalg.norm(response, ord=2)),
    )


def fit(rho):
    odd = np.trace(ODD @ rho).real
    even = 1 - odd
    gap = log(even / (2 * odd))
    eig = np.linalg.eigvalsh(rho)
    target = even / 6 * EVEN + odd / 3 * ODD
    return {
        "odd": float(odd),
        "spectrum": eig.tolist(),
        "gap_from_sector_averages": gap,
        "departure": float(np.linalg.norm(rho - target)),
        "one_holder_departure": float(
            np.linalg.norm(
                np.trace(rho.reshape(3, 3, 3, 3), axis1=1, axis2=3) - np.eye(3) / 3
            )
        ),
    }


def phase():
    # Test the actual local generator on the registered tree. Prepare one
    # of two launch ports or a coherent alternative on a fresh comparison.
    path = meeting_source.FORK
    peers = meeting_source.inspect(meeting_source.read())
    machine, _, _ = meetings.bridge_trial(
        peers, [2] + [1] * 6, path, meeting_source.FORK_EDGES
    )
    order = [
        next(
            i
            for i, word in enumerate(machine.words)
            if word[machine.owners.index(u)] == 2
        )
        for u in path
    ]
    from scipy.linalg import expm

    rows = {}
    for k, (a, b) in enumerate(meeting_source.FORK_EDGES):
        # Other disjoint visits have two background colours on these inputs.
        active = next(layer for layer in machine.layers if k in layer)
        u = expm(-1j * machine._generator(active))[np.ix_(order, order)]
        gate = u[np.ix_([a, b], [a, b])]
        assert abs(gate.conj().T @ gate - np.eye(2)).max() < 1e-12
        starts = np.array([[1, 0], [0, 1], [1, 1j], [1, -1j]], complex)
        starts[2:] /= np.sqrt(2)
        rows[NAMES[a] + NAMES[b]] = (abs(gate @ starts.T) ** 2).round(13).tolist()
    return rows


def read_times(joint, tests):
    rho, _, _ = infer(np.asarray(joint))
    calibrated = fit(rho)
    if calibrated["departure"] > 1e-10:
        raise ValueError("The even or odd sector has an unresolved splitting")
    gap = calibrated["gap_from_sector_averages"]
    steps = {}
    for (a, b), (left, right) in tests.items():
        steps[a + b] = atan2(left[3] - left[2], left[0] - left[1]) / gap
        steps[b + a] = atan2(right[2] - right[3], right[1] - right[0]) / gap
    return steps


def run():
    rec = read()
    visits = entries(rec)
    counts = set(map(tuple, visits.values()))
    assert len(counts) == 1
    trials = []
    for w in (0, 0.5, 1):
        joint = simultaneous(next(iter(counts)), w)
        rho, error, gain = infer(joint)
        trials.append(
            {
                "zero_fraction": w,
                **fit(rho),
                "held_error": error,
                "inversion_gain": gain,
                "equal_zero_minus_positive": float(joint[12, 12] - joint[0, 0]),
                "paired_filters": joint.round(14).tolist(),
            }
        )
    checks = phase()
    return {
        "manifest_sha256": rec["manifest_sha256"],
        "visit_sha256": digest(FILE),
        "pre_visit": {k: [str(x) for x in row] for k, row in visits.items()},
        "phase_checks": checks,
        "local_intervals": read_times(trials[1]["paired_filters"], checks),
        "trials": trials,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
