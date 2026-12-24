"""Blind the identities and local origins before inference. Reveal them only at scoring."""

from collections import Counter
import json
from random import Random
import numpy as np

from ..hinge import law
from ..hinge.screen import Screen
from ..hinge_corners.kernel import prepared
from .kernel import release
from . import late


def obscure(n, seed):
    rng = Random(seed + 1000)
    labels = rng.sample(range(n), n)
    lanes = np.array([[3 * i + k for k in rng.sample(range(3), 3)] for i in labels])
    offsets = np.array([rng.randrange(3) for _ in lanes])
    offsets -= min(offsets)
    return lanes, offsets


def trial(level, root, seed, control=False):
    s = Screen(level)
    opening = law.opening(s, seed)
    rank = np.arange(s.n_corners)[::-1] if level % 2 else None
    if control:
        _, book, digest = prepared(s, opening, 40, root, rank)
    else:
        book, digest = release(s, opening, 40, root, rank)
    lanes, offsets = obscure(s.n_homes, seed)
    reports = book.sum(axis=2).reshape(len(book), -1)
    histories = np.stack(
        [reports[8 + o : 30 + o, l].T for l, o in zip(lanes, offsets, strict=True)]
    )
    options, filtered = late.matches(histories)
    sizes = Counter(len(row) for row in options)
    if set(sizes) != {1}:
        raise ValueError(
            f"Ties or misses at level {level} on control={control}: {sizes}"
        )
    fit = late.network(options)
    prediction = late.forecast(histories, fit)
    constant = late.forecast(histories, fit, True)
    mates, weights, rates, starts = fit
    actual = (3 * s.across + s.back).ravel()
    ids = lanes.ravel()
    if not np.array_equal(ids[mates], actual[ids]) or not np.array_equal(
        offsets, starts
    ):
        raise ValueError("Wrong pairing or origins")
    launch = abs(reports[0, actual[ids]])
    gain = int(abs(weights[0]))
    if (
        gain != (5 if control else 315)
        or np.any(launch % gain)
        or not (rates * (5 if control else launch // gain - 1) == 1).all()
    ):
        raise ValueError("Wrong response")
    if np.any(weights != np.sign(reports[0, actual[ids]]) * gain):
        raise ValueError("Wrong orientation")
    observed = reports[30 + max(offsets) : 38 + max(offsets), ids]
    if not np.array_equal(observed, prediction):
        raise ValueError("Missed held continuations")
    return dict(
        level=level,
        seed=seed,
        root=root,
        reverse=bool(level % 2),
        control=control,
        sha256=digest,
        gain=gain,
        lanes=len(ids),
        trials=len(ids) * (len(ids) - 3) * len(late.LAGS),
        filtered=filtered,
        lag_counts=dict(sorted(Counter(str(row[0][1]) for row in options).items())),
        forced_origin_misses=sum(row[0][1] != 1 for row in options),
        rates=dict(sorted(Counter(map(str, rates[::3])).items())),
        held=observed.size,
        constant_misses=int(np.count_nonzero(constant != observed)),
    )


def survey(control=False):
    return [trial(l, r, 14130278 + l, control) for l, r in enumerate((0, 12, 7, 5))]


if __name__ == "__main__":
    import sys

    print(json.dumps(survey("--control" in sys.argv), indent=2))
