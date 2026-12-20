"""Independent local test. No imports of the primary reader or simulator calls."""

from base64 import b64decode
from functools import cache
from itertools import product
import json
from zlib import decompress

import numpy as np

from ...chime.sphere import sphere
from . import mail_runs, runs

BITS = tuple(product((0, 1), repeat=2))
FACES = np.asarray(sphere(0))
STATIONS = (1, 11)


def chart():
    """Use only the declared L0 chart. Orient each ring by its least directed edge."""
    c = np.zeros((12, 30))
    for corner in range(12):
        members = set(np.flatnonzero((FACES == corner).any(1)))
        edges = [(a, b) for a, b in runs.PAIRS if {a, b} <= members]
        start, at = min(edges)
        path = [start, at]
        while len(path) < 5:
            (at,) = {v for edge in edges if at in edge for v in edge} - set(path)
            path.append(at)
        for a, b in zip(path, path[1:] + path[:1], strict=True):
            c[corner, runs.PAIRS.index((min(a, b), max(a, b)))] = 1 if a < b else -1
    return c


C = chart()


def incident(home):
    return [e for e, ends in enumerate(runs.PAIRS) if home in ends]


def pulses(home, bits):
    """Net gains for the 160 writes starting at local write 5."""
    pattern = np.zeros(160, dtype=int)
    for start, bit in zip((0, 96), bits, strict=True):
        for k in range(start + bit, start + bit + 16, 4):
            pattern[k : k + 2] = (1, -1) if home == 1 else (-1, 1)
    return pattern


def local_input(home, info, tape):
    raw = decompress(b64decode(info["records"]))
    # Slice this home before decoding gain words. Neither peers nor signs enter.
    words = (
        np.frombuffer(raw, dtype=np.uint8).reshape(20, -1, 3)[home, 4:164].astype(int)
    )
    gains = (words // 3 % 3 - words // 27).sum(axis=1)
    edges = incident(home)
    close = tape["close"][4:164, edges]
    midpoint = (tape["lo"][5:165, edges] + tape["hi"][5:165, edges]) / 2
    ring = tape["rate"][4:164, FACES[home]]
    samples = np.column_stack((close, midpoint, ring[:, :, 1], ring[:, :, 3]))
    assert samples.shape == (160, 12)
    return gains, samples


@cache
def templates(home, own, offset=0, mode="joint"):
    """Second-order prediction on ring angles, keeping only three local closes.

    The cut has zero circulation and no support at either receiver. Its
    amplitude drops out. The kick is 12/25 and drift 1/3 per active write.
    """
    edges = incident(home)
    local = C[:, edges]
    lap = C @ C.T
    out = []
    for other in BITS:
        a, b = (own, other) if home == 1 else (other, own)
        drive = np.vstack((np.zeros(2), np.column_stack((pulses(1, a), pulses(11, b)))))
        # Include write 4 in the recurrence for a one-write advance.
        remote = int(home == 1)
        drive[:, remote] = np.roll(drive[:, remote], offset)
        if mode == "own":
            drive[:, remote] = 0
        elif mode == "other":
            drive[:, 1 - remote] = 0
        turns = drive @ C[:, [0, 9]].T
        incoming = drive[:, 0 if home == 1 else 1]
        phi = np.zeros(12)
        previous = phi.copy()
        electric = np.zeros(3)
        rows = []
        for theta, kick in zip(turns, incoming, strict=True):
            triplet = np.sin(phi / 3)
            doublet = np.sin(phi / 2)
            force = (
                (2 / 5) * phi if mode == "linear" else (12 / 25) * (triplet + doublet)
            )
            electric -= local.T @ force
            electric[0] += kick
            rows.append(
                np.concatenate(
                    (
                        electric,
                        electric,
                        3 * triplet[FACES[home]],
                        -2 * doublet[FACES[home]],
                    )
                )
            )
            previous, phi = phi, 2 * phi - previous + (theta - lap @ force) / 3
        out.append(rows[1:])
    return np.array(out)


def decide(home, gains, samples):
    (own,) = (b for b in BITS if np.array_equal(pulses(home, b), gains))

    def score(m, length=160):
        return -np.square(samples[:length] - m[:, :length]).sum(axis=(1, 2)) / 6

    joint = templates(home, own)
    scores = dict(
        joint=score(joint),
        linear=score(templates(home, own, mode="linear")),
        sum=score(
            templates(home, own, mode="own") + templates(home, own, mode="other")
        ),
    )
    offsets = (-1, 0, 1)
    shifted = np.stack([score(templates(home, own, j)) for j in offsets], axis=1)
    candidates = [
        [list(BITS[i]), offsets[j]] for i, j in np.argwhere(shifted == shifted.max())
    ]
    windows = [BITS[np.argmax(score(joint, k))][0] for k in (3, 16, 64)]
    return own, BITS[np.argmax(scores["joint"])], windows, scores, candidates


def test_projection_and_lag():
    np.testing.assert_array_equal(C @ runs.W, 0)
    for home in STATIONS:
        np.testing.assert_array_equal(runs.W[incident(home)], 0)
        assert incident(home)[0] == (0 if home == 1 else 9)
    # Contrast two send times at 11 under fixed sends at 1. Nonlinear
    # response allows the local send time to change the remote contrast.
    first = []
    for own in ((0, 0), (1, 0)):
        d = templates(1, own)[0] - templates(1, own)[2]
        np.testing.assert_allclose(d[:3], 0, atol=1e-12)
        first.append(d[3, 0])
    assert -0.01 < first[1] < first[0] < -0.009


def readings():
    for _, (info, tape, _) in mail_runs.load():
        yield {home: decide(home, *local_input(home, info, tape)) for home in STATIONS}


def test_independent_local_choices():
    # Finish both decisions on all settlements before loading the comparison.
    inferred = list(readings())
    saved = json.loads((mail_runs.HERE / "mail.json").read_bytes())["rows"]
    assert len(inferred) == len(saved) == 48
    correct = np.array(
        [[row[h][1] == row[12 - h][0] for h in STATIONS] for row in inferred]
    )
    assert correct.sum(axis=0).tolist() == [41, 33]
    assert correct.all(axis=1).sum() == 29
    for decisions, row in zip(inferred, saved, strict=True):
        for home in STATIONS:
            target = row[str(home)]
            assert list(decisions[12 - home][0]) == target["actual"]
            _, choice, windows, scores, candidates = decisions[home]
            assert list(choice) == target["choice"]
            assert windows == [target[k] for k in ("before", "short", "early")]
            assert candidates == target["candidates"]
            for k, values in scores.items():
                np.testing.assert_allclose(
                    values, target["scores"][k], rtol=0, atol=1e-8
                )
