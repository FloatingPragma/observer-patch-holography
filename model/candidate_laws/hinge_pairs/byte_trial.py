"""One fixed multiplicative change of labels per home. No large integers reach the decoder."""

import json
from random import Random
import numpy as np

from ..hinge import law
from ..hinge.screen import Screen
from ..hinge_corners.kernel import prepared
from .kernel import release
from .late_trial import obscure
from .middle import middle
from .byte_reader import P, inv, recover


def decode(histories):
    rule = recover(histories)
    width = int(rule.starts.max())
    if width > 7:
        raise ValueError("Need 15 shared deliveries")
    shared = np.concatenate(
        [v[:, 7 - o : 22 - o] for v, o in zip(histories, rule.starts, strict=True)]
    ).T.astype(np.int64)
    held = rule.extend(shared[-3:], 0, 11 + width)[-8:]
    for start in range(13):
        if not np.array_equal(
            shared, rule.extend(shared[start : start + 3], start, 15)
        ):
            raise ValueError("Cannot reconstruct the other reports")
    if not np.array_equal(
        middle(rule.mate, rule.a, shared[:-2], shared[2:]), shared[1:-1]
    ):
        raise ValueError("Cannot interpolate an isolated group")
    damaged = shared.copy()
    damaged[[0, -1]] = (damaged[[0, -1]] + 1) % P
    if not np.array_equal(rule.correct(damaged), shared):
        raise ValueError("Failed to repair two bad groups")
    damaged[5] = (damaged[5] + 2) % P
    if not np.array_equal(rule.correct(damaged), shared):
        raise ValueError("Failed to repair three bad groups")
    return rule, held


def run(level, root, seed, control=False):
    s = Screen(level)
    opening = law.opening(s, seed)
    rank = np.arange(s.n_corners)[::-1] if level % 2 else None
    if control:
        _, book, digest = prepared(s, opening, 40, root, rank)
    else:
        book, digest = release(s, opening, 40, root, rank)
    lanes, offsets = obscure(s.n_homes, seed)
    rng = Random(seed + 2000)
    scales = np.array([rng.randrange(1, P) for _ in lanes])
    original = book.sum(axis=2).reshape(40, -1)
    ids = lanes.ravel()
    reports = ((original[:, ids] % P) * scales.repeat(3) % P).astype(np.uint8)
    histories = np.stack(
        [reports[8 + o : 30 + o, 3 * i : 3 * i + 3].T for i, o in enumerate(offsets)]
    )
    rule, held = decode(histories)
    actual = (3 * s.across + s.back).ravel()
    if not np.array_equal(ids[rule.mate], actual[ids]) or not np.array_equal(
        offsets, rule.starts
    ):
        raise ValueError("Wrong pairing or origins")
    gain = 5 if control else 315
    if rule.square != gain**2 % P or not np.array_equal(
        rule.scales, (scales * inv(scales[0])) ** 2 % P
    ):
        raise ValueError("Wrong relative calibration")
    denom = (
        5 if control else (abs(original[0, actual[ids]]) // gain - 1).astype(np.int64)
    )
    if not ((rule.h * denom) % P == 1).all():
        raise ValueError("Wrong response")
    observed = reports[30 + max(offsets) : 38 + max(offsets)]
    if not np.array_equal(held, observed):
        raise ValueError("Missed byte forecasts")
    return dict(
        level=level,
        seed=seed,
        root=root,
        reverse=bool(level % 2),
        control=control,
        sha256=digest,
        lanes=len(ids),
        gain_square=rule.square,
        distinct_factors=len(set(scales)),
        held=held.size,
        held_zeros=int((held == 0).sum()),
        recovered=15 * len(ids),
    )


def survey(control=False):
    return [run(l, r, 14130282 + l, control) for l, r in enumerate((0, 12, 7, 5))]


if __name__ == "__main__":
    import sys

    print(json.dumps(survey("--control" in sys.argv), indent=2))
