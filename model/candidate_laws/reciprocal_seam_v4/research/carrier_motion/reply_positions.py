"""A single observer locates a stationary answering detector from local returns.

Six frequencies of a returning letter and normalization determine any
mixture on the seven registered sites. For the moving trials each terminal
sighting locally arms a stationary responder on a separate preparation.
The sender gets no location, remote time or incoming path label.
"""

import json
from fractions import Fraction as F
from math import prod

import numpy as np

from ..observer_clock import echo
from . import all_sources, inside_overlap, inside_sky, meetings, one_colour, sky_pulses
from .registration import HERE, digest

LAST = 32
NAMES = "ABCDEFG"


def responses(layers, sender, receiver, last=LAST):
    # A local sighting is an immediate answer. On such a trial the
    # apparatus sends no signal, so its later indicators are all zero.
    if receiver == sender:
        return [0] * last
    blank = dict.fromkeys(range(7), (0, 0))
    live = blank | {sender: (1, 0)}
    answered = []
    data = []
    for n in range(1, last + 1):
        gate = layers[(n - 1) % len(layers)]
        # Every amplitude at this step has denominator 2**n.
        answered = [echo.step(a, gate) for a in answered]
        live = echo.step(live, gate)
        if live[receiver] != (0, 0):
            answered.append(blank | {receiver: live[receiver]})
            live[receiver] = (0, 0)
        # Histories with distinct click records add as probabilities.
        power = sum(x * x + y * y for x, y in [a[sender] for a in answered])
        assert 0 <= power <= 4**n
        data.append(power)
    return data


def pivots(matrix):
    basis = {}
    for i, row in enumerate(matrix):
        v = np.array([F(x) for x in row], object)
        for k, u in basis.items():
            v -= v[k] * u
        if any(v):
            j = next(j for j, z in enumerate(v) if z)
            basis[j] = v / v[j]
            yield i


def calibration(fork, sender):
    layers = [[fork["edges"][i] for i in row] for row in fork["layers"]]
    integer = np.vstack(
        [
            np.ones(7, dtype=object),
            np.array(
                [responses(layers, sender, target) for target in range(7)], object
            ).T,
        ]
    )
    times = list(pivots(integer))
    assert times[0] == 0 and len(times) == 7
    det, inverse = all_sources.inverse(integer[times])
    masses = np.array([4**i for i in range(len(integer))], object)
    reader = inverse * masses[times]
    probability = integer * np.array([F(1, m) for m in masses], object)[:, None]
    assert np.array_equal(reader @ probability[times], np.eye(7, dtype=int))
    return probability, reader, times, det / prod(masses[times])


def local_frame(index):
    # Fix a cut of mean 2 so that all other labels remain in view at
    # each centre. Each bank knows the end calibration, no pulse timings.
    delays = inside_overlap.record(index % 2)[0] / inside_overlap.UNITS[index % 2]
    offsets = delays - delays[index]
    # Select three independent non-central references by their measured
    # Gram matrix. Floating zeros cannot be used as exact pivots here.
    pilot = []
    for k in range(7):
        if np.linalg.matrix_rank(offsets[pilot + [k]], tol=1e-8) > len(pilot):
            pilot.append(k)
    m, y, v, available = inside_overlap.fit((2 + offsets)[None], pilot)
    assert available.all() and abs(m - 2).max() < 1e-12
    return y[0], v[0], pilot


def run():
    archive, base = meetings.read()
    fork = base["fork"]
    cal = [calibration(fork, i) for i in range(7)]
    tab = one_colour.counts(fork, "terminal")
    # Repeat the six launches of the one-mark trial on fresh copies,
    # independently at both stops. The release prior never enters the reader.
    marks = json.loads((HERE / "one_colour.json").read_bytes())
    shift = np.array(marks["kinematics"]["perturbations_of_43_each"])
    prep = np.vstack([43 + shift, 43 - shift])
    sites = np.stack([prep @ tab[k] for k in (5, 7)], axis=1) * F(1, 301 * 64)
    assert (sites.sum(axis=-1) == 1).all()
    # A given sender receives only its own six terminal frequencies.
    signals = [sites @ prob.T for prob, *_ in cal]
    raw = inside_sky.read()
    group = raw["receivers"][0]["tapes"][-1]
    q, _, d = inside_sky.tables(raw, group["trace"])
    comparison = inside_sky.infer(q, d)[0][:7]
    # C's B,D,F orientation from the pass tests. Reserve all current
    # measurements for the independent comparison in that orientation.
    xyz = inside_overlap.fit(inside_overlap.record(0)[:1], inside_sky.ANCHORS)[1][0]
    rows = {}
    for i, (prob, reader, times, det) in enumerate(cal):
        out = signals[i][:, :, times] @ reader.T
        assert np.array_equal(out, sites)
        for observed, (p, *_) in zip(signals, cal, strict=True):
            assert np.array_equal(out @ p.T, observed)
        y, local, pilot = local_frame(i)
        x = np.array(out, float) @ local
        # Match the common four labels only after constructing local
        # positions and reserve the remaining three for a check.
        a = inside_overlap.ANCHORS
        unit = np.full(4, 2.0)
        _, rot, offset = inside_overlap.correspondence(unit, y[a], unit, xyz[a])
        assert abs(y @ rot + offset - xyz).max() < 1e-12
        check = abs(y @ rot + offset - comparison).max()
        forecast = inside_sky.local_kinematics(sky_pulses.TEAMS[i % 2], comparison)
        error = abs(2 * x @ rot + offset - forecast).max()
        assert max(check, error) < 1e-9
        velocity = (x[:, 1] - x[:, 0]) / 2
        assert np.linalg.matrix_rank(velocity, 1e-7) == 3
        rows[NAMES[i]] = {
            "axes": [NAMES[k] for k in pilot],
            "to_C": {"matrix": rot.tolist(), "offset": offset.tolist()},
            "max_location_error": float(check),
            "max_mean_error": float(error),
            "stops": times[1:],
            "determinant": str(det),
            "max_error_gain": str(abs(reader[:, 1:]).sum(axis=1).max()),
            "calibration": one_colour.strings(prob[1:]),
            "local_inputs": one_colour.strings(signals[i][:, :, times[1:]]),
            "positions": x.tolist(),
            "per_write": velocity.tolist(),
            "other_predictions_per_launch_stop": (len(cal) - 1) * LAST,
        }
    return {
        "manifest_sha256": archive["manifest_sha256"],
        "source_sha256": digest(meetings.RECEIPT),
        "mix_sha256": digest(HERE / "one_colour.json"),
        "position_reference": inside_sky.PIN,
        "senders": rows,
    }


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
