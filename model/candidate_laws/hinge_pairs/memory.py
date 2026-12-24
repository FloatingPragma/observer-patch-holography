"""An equivalent six-register packet send and a lower bound from actual replies."""

from collections import Counter
import json

import numpy as np
from flint import fmpz_mat, nmod_mat

from ..hinge import law
from ..hinge.screen import Screen
from ..hinge_corners.kernel import prepared
from .kernel import release
from . import link_single, retention, retention_trial, turn_trial
from .survey_trial import receipt


def evolve(c, launch, d, steps):
    """Use only the calibration and observed launch. No incoming history."""
    a = launch.copy()
    b = np.zeros_like(a)
    x = np.repeat(launch[:, None, :], 3, axis=1)
    r = d - 3
    for _ in range(steps):
        mean = retention.exact(x.sum(axis=1) + r * a + retention.turn(b, c.order), d)
        sent = c.gain * (2 * mean[:, None, :] - x)
        a, b = c.gain * b, c.gain * (2 * mean - a)
        incoming = sent.reshape(-1, 3)[c.peer[:, None], c.slot] * c.sign[:, None]
        x = incoming.reshape(-1, 3, 3)
        stored = (r * (a * a + b * b) + 2 * a * retention.turn(b, c.order)).sum(axis=1)
        yield incoming, stored


def additional(inputs, means):
    """Real rank increment. Infer both ranks exactly even on small examples."""
    known = np.column_stack([np.ones(len(inputs), dtype=object), inputs])
    both = np.column_stack([known, means])
    r = nmod_mat((both % 241).astype(int).tolist(), 241).rank()
    if r == both.shape[1]:
        return means.shape[1]
    return fmpz_mat(both.tolist()).rank() - fmpz_mat(known.tolist()).rank()


def bounds(x, m):
    """One sequence of nine incoming and three measured mean channels per home."""
    if len(x) != len(m) or x.shape[1] != m.shape[1]:
        raise ValueError("Unmatched sequences")
    one = []
    two = []
    for a, b in zip(x.swapaxes(0, 1), m.swapaxes(0, 1), strict=True):
        u = a.reshape(len(a), 9)
        one.append(additional(u, b))
        two.append(
            additional(
                np.column_stack([u[:-1], u[1:]]), np.column_stack([b[:-1], b[1:]])
            )
        )
    return one, two


def experiment(level, control=False):
    screen = Screen(level)
    seed = 14130308 + level
    root = (7, 0, 12)[level]
    rank = np.arange(screen.n_corners)[::-1] if level == 0 else None
    opening = law.opening(screen, seed)
    if control:
        _, book, digest = prepared(screen, opening, 40, root, rank)
    else:
        book, digest = release(screen, opening, 40, root, rank)
    training = book.copy()
    training[32:] = 0
    _, contrast, lanes, _, slots = turn_trial.read(training, seed)
    n = len(lanes)
    reports = np.take_along_axis(
        receipt(book, lanes), slots[None, :, None, :], axis=3
    ).reshape(40, -1, 3)
    c = retention.calibrate(reports[:2], contrast[0])
    _, h, _ = link_single.read(
        reports[:2].reshape(2, n, 3, 3).transpose(0, 1, 3, 2),
        c.peer.reshape(n, 3) // 3,
        c.peer.reshape(n, 3) % 3,
    )
    d = np.array([v.denominator for v in h], dtype=object)[:, None]
    if np.any(h * d[:, 0] != 1):
        raise ValueError("Non-reciprocal local response")
    launch = retention.exact(c.aligned(reports[:1]).reshape(n, 3, 3)[:, 0], c.gain)
    forecast = []
    balances = []
    for words, store in evolve(c, launch, d, 40):
        forecast.append(words)
        balances.append(store + (words.reshape(n, 9) ** 2).sum(axis=1))
    if not np.array_equal(forecast, reports):
        raise ValueError("Six-register prediction missed")
    _, audit, _ = retention_trial.audit(c, reports, control)
    if not np.array_equal(balances, audit):
        raise ValueError("Power disagreement")
    raw = retention.exact(c.aligned(reports[1:]) + c.gain * reports[:-1], 2 * c.gain)
    x = reports[:-1].reshape(39, n, 3, 3)
    m = raw.reshape(39, n, 3, 3)
    if np.any(m != m[:, :, :1]):
        raise ValueError("Replies disagree")
    one, two = bounds(x, m[:, :, 0])
    return dict(
        level=level,
        seed=seed,
        control=control,
        root=root,
        reverse=level == 0,
        sha256=digest,
        homes=n,
        original=int(3 * (d - 3).sum()),
        shortened=6 * n,
        checked=reports.size,
        held=reports[32:].size,
        balances=audit.size,
        one=dict(sorted(Counter(map(str, one)).items())),
        two=dict(sorted(Counter(map(str, two)).items())),
        inconclusive=[i for i, k in enumerate(two) if k < 6],
    )


def survey(control=False):
    return [experiment(level, control) for level in range(3)]


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--control", action="store_true")
    print(json.dumps(survey(parser.parse_args().control), indent=2))
