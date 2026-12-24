"""Audit one erased home at a time against the complete transport balance."""

from collections import Counter
import json
import numpy as np
from ..hinge import law
from ..hinge.screen import Screen
from ..hinge_corners.kernel import prepared
from .kernel import release
from . import turn_trial, link_single
from . import retention as meter
from .survey_trial import receipt


def audit(c, book, control):
    """Use every measured transfer from launch. No late estimate enters."""
    n = len(book[0]) // 3
    g, h, _ = link_single.read(
        book[:2].reshape(2, n, 3, 3).transpose(0, 1, 3, 2),
        c.peer.reshape(n, 3) // 3,
        c.peer.reshape(n, 3) % 3,
    )
    y = c.aligned(book).reshape(len(book), n, 3, 3)
    first = meter.exact(y[0], g)
    if np.any(first != first[:, :1]) or np.any(first <= 0):
        raise ValueError("Inconsistent launch")
    launch = first[:, 0]
    d = np.array([5] * n, dtype=object) if control else launch.sum(axis=1) - 1
    if np.any(h * d != 1):
        raise ValueError("Inconsistent first return")
    start = d * (launch**2).sum(axis=1)
    amount = start.copy()
    history = []
    for incoming, outgoing in zip(book, y, strict=True):
        flow = (incoming.reshape(n, 3, 3) ** 2 - outgoing**2).sum(axis=(1, 2))
        if flow.sum() != 0:
            raise ValueError("Unbalanced transport")
        amount = g**2 * amount + flow
        if min(amount) < 0:
            raise ValueError("Negative power")
        history.append(amount)
    return d, np.stack(history), int(start.sum())


def trial(level, control=False):
    s = Screen(level)
    seed = 14130305 + level
    root = (0, 12, 7)[level]
    rank = np.arange(s.n_corners)[::-1] if level == 1 else None
    opening = law.opening(s, seed)
    if control:
        _, book, digest = prepared(s, opening, 40, root, rank)
    else:
        book, digest = release(s, opening, 40, root, rank)
    _, contrast, lanes, _, slots = turn_trial.read(book, seed)
    n = len(lanes)
    x = receipt(book, lanes)
    reports = np.take_along_axis(x, slots[None, :, None, :], axis=3).reshape(
        len(x), -1, 3
    )
    c = meter.calibrate(reports[:2], contrast[0])
    tail = reports[32:]
    # All rows are leave-one-out. Test a literal blank for the first receiver too.
    recovered, m, wrong = meter.read(c, tail, np.arange(3 * n))
    blank = tail.copy()
    blank[:, :3] = None
    first, means, _ = meter.read(c, blank, np.arange(3))
    if not np.array_equal(first, recovered[:, :1]) or not np.array_equal(
        means, m[:, :1]
    ):
        raise ValueError("Erased row leak")
    u = recovered[:-1]
    measured = meter.divisors(c.gain, c.order, u.sum(axis=2), m)
    live = np.array([d is not None for d in measured])
    d = np.array(measured, dtype=object)[live]
    enough = u[:, live]
    e, one, external = meter.energy(enough, m[:, live], c.order[live], c.gain, d)
    expected, hist, power = audit(c, reports, control)
    if not np.array_equal(recovered, tail[1:].reshape(recovered.shape)):
        raise ValueError("Wrong missing reports")
    if not np.array_equal(expected[live], d) or not np.array_equal(
        e, hist[33:38, live]
    ):
        raise ValueError("Wrong recovered balance")
    return dict(
        level=level,
        seed=seed,
        root=root,
        reverse=level == 1,
        control=control,
        sha256=digest,
        homes=n,
        correct=recovered.size,
        copy_misses=wrong,
        ties=np.flatnonzero(~live).tolist(),
        divisors=dict(sorted(Counter(map(str, d)).items())),
        launch=power,
        verified=e.size,
        external_misses=external,
        one_sum_misses=one,
    )


def survey(control=False):
    return [trial(i, control) for i in range(3)]


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--control", action="store_true")
    print(json.dumps(survey(parser.parse_args().control), indent=2))
