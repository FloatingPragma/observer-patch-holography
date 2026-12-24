"""Distinguish two laws on fresh, damaged observer reports."""

import json
from random import Random
import numpy as np
from flint import fmpq as Q
from ..hinge import law
from ..hinge.screen import Screen
from ..hinge_pairs import kernel as fixed
from . import kernel, books


def disguise(data, seed):
    rng = Random(seed + 500)
    changed = data.copy()
    for i in range(data.shape[1]):
        order = list(range(1, len(data)))
        rng.shuffle(order)
        for t, idx in enumerate(order, 1):
            changed[t, i] = (
                Q(rng.randrange(1, 100), rng.randrange(1, 100)) * data[idx, i]
            )
    return changed


def predict(screen, records, constant):
    """Use a candidate only after correction. Compute sends from measured exchanges."""
    links = books.Links(screen, records[0])
    q = links.launch
    r = q.sum(axis=1, keepdims=True) - 4
    start = (r + 3) * (q * q).sum(axis=1, keepdims=True)
    total = start
    a, b = np.zeros_like(q), q  # The first delivery already includes the launch turn.
    for x in records:
        sent = links.align(x)
        total = total + (x * x - sent * sent).sum(axis=(1, 2))[:, None]
        s = Q(1) if constant else total / start
        internal = r * a + np.roll(b, 1, axis=1) - np.roll(b, -1, axis=1)
        z = 2 * (x.sum(axis=2) + s * internal) / (3 + r * s * s)
        a, b = b, s * z - a
    return links.receive(z[:, :, None] - x)


def direction(a, b):
    if np.array_equal(a, b):
        return True
    scale = next((x / y for x, y in zip(a.flat, b.flat, strict=True) if y), Q(1))
    return scale > 0 and np.array_equal(a, b * scale)


def experiment(level, control=False, fresh=False):
    screen = Screen(level)
    seed = (14130322 if fresh else 14130318) + level
    root = ((9, 10) if fresh else (7, 0, 12))[level]
    reverse = level == (0 if fresh else 1)
    rank = np.arange(screen.n_corners)[::-1] if reverse else None
    opening = law.opening(screen, seed)
    data, trace = (fixed if control else kernel).release(screen, opening, 5, root, rank)
    if control:
        for i, row in enumerate(data, 1):
            row *= Q(1, fixed.GAIN**i)
    # One different receiver replaced in every calibrated group.
    damaged = data.copy()
    for i, row in enumerate(damaged):
        row[i] = row[i + 1]
    if not np.array_equal(books.Links(screen, damaged[0]).ordered(damaged), data):
        raise ValueError("Calibrated recovery failed")
    raw = disguise(data[:-1], seed)
    tests = {}
    successful = None
    for case in ("clean", "flip", "copy"):
        book = raw.copy()
        if case == "flip":
            book[:, 0] *= -1
        if case == "copy":
            book[:, 0] = raw[:, 1]
        try:
            rebuilt, stats = books.decode(screen, book)
        except books.Tied as exc:
            tests[case] = str(exc)
            continue
        if not np.array_equal(rebuilt, data[:-1]):
            raise ValueError("Wrong result accepted")
        tests[case] = stats
        successful = rebuilt
    forecasts = {}
    # Each successful reconstruction was compared word for word. Score once.
    if successful is not None:
        for name in ("ratio", "fixed"):
            y = predict(screen, successful, name == "fixed")
            forecasts[name] = dict(
                exact=int((y == data[-1]).all(axis=(1, 2)).sum()),
                projective=sum(
                    int(direction(a, b)) for a, b in zip(y, data[-1], strict=True)
                ),
            )
    return dict(
        level=level,
        seed=seed,
        root=root,
        reverse=reverse,
        control=control,
        sha256=trace,
        homes=screen.n_homes,
        tests=tests,
        forecasts=forecasts,
    )


def survey(control=False):
    return [
        experiment(level, control, fresh)
        for fresh in (False, True)
        for level in range(2 if fresh else 3)
    ]


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--control", action="store_true")
    print(json.dumps(survey(parser.parse_args().control), indent=2))
