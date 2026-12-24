"""Two-panel comparison on full Level 1 repairs. No target coordinates."""

from hashlib import sha256
from itertools import combinations
import json
import numpy as np

from ..hinge import law
from ..hinge.screen import Screen
from ..hinge_corners.kernel import prepared
from .kernel import release
from . import turn_reader, turn_trial, surface_fit
from . import survey_reader as reader


def receipt(book, lanes):
    return book.transpose(0, 1, 3, 2).reshape(len(book), -1, 3)[:, lanes]


def experiment(seed, root, reverse, control=False):
    screen = Screen(1)
    opening = law.opening(screen, seed)
    rank = np.arange(screen.n_corners)[::-1] if reverse else None
    traces = sha256()

    def shoot(setting, length):
        if control:
            _, book, digest = prepared(screen, setting, length, root, rank)
        else:
            book, digest = release(screen, setting, length, root, rank)
        traces.update(bytes.fromhex(digest))
        return book, digest

    pilot, pilot_digest = shoot(opening, 40)
    _, contrasts, lanes, _, _ = turn_trial.read(pilot, seed)
    mate = turn_reader.recover(contrasts[0]).mate
    sites, p, q, arms, groups = reader.stations(mate, surface_fit.surface(mate))
    if (len(sites), len(p), len(q)) != (12, 60, 20):
        raise ValueError("Wrong station counts")

    def read(record):
        # P keeps first signs. The two late panels keep all external words.
        signs = np.sign(record[0].reshape(-1, 3)[arms])
        if np.any(signs != signs[:, 0, None]) or np.any(signs == 0):
            raise ValueError("No definite sign")
        return (
            signs[:, 0].astype(int),
            record[4:, q].transpose(1, 0, 2, 3),
            record[4:, p].reshape(-1),
        )

    def shot(pressed):
        switch = np.ones(screen.n_homes, dtype=int)
        for i in pressed:
            switch[lanes[sites[i], 0] // 3] = -1
        setting = opening * switch[:, None] * switch[screen.across]
        b, _ = shoot(setting, 12)
        return read(receipt(b, lanes))

    blank = shot([])
    for x, y in zip(read(receipt(pilot[:12], lanes)), blank, strict=True):
        if not np.array_equal(x, y):
            raise ValueError("Blank changed")

    def table(settings):
        early, outside, inside = (
            np.stack(x) for x in zip(*(shot(t) for t in settings), strict=True)
        )
        return (early != blank[0]) @ groups, outside - blank[1], inside - blank[2]

    n = len(sites)
    dp, dq, di = table([(i,) for i in range(n)])
    if np.any((dp != 0) & (dp != 1)):
        raise ValueError("Nonbinary sharp count")
    info, odd, signed = reader.chart(dp)
    words = reader.signatures(dp)
    code = reader.guarantee(words)
    individual = [reader.rank(dq[:, i]) for i in range(len(q))]
    joint = reader.rank(dq)
    subsets = list(combinations(range(n), 2))
    order = np.argsort(law.splitmix(seed + 6000, len(subsets)))
    pairs = [subsets[i] for i in order]
    yp, yq, yi = table(pairs)
    # Conceal Q and settings from the decoder. Introduce unknown counter faults.
    corrupted = yp.copy()
    for i, row in enumerate(corrupted):
        for j in range(code["radius"]):
            k = (i + j) % len(row)
            row[k] = (row[k] + 1 + i % 3) % 4
    recovered = reader.correct(words, corrupted, code["radius"])
    if not np.array_equal(recovered, yp):
        raise ValueError("Failure to correct")
    presses = reader.decode(dp, recovered)
    target = presses @ dq.reshape(n, -1)
    observed = yq.reshape(len(yq), -1)
    if not np.array_equal(target, observed):
        raise ValueError("Missed Q")
    if joint == n and not np.array_equal(reader.decode(dq, yq), presses):
        raise ValueError("Panel disagreement")
    solo = 0
    for i, r in enumerate(individual):
        if r == n:
            if not np.array_equal(reader.decode(dq[:, i], yq[:, i]), presses):
                raise ValueError("Solo reading disagrees")
            solo += len(presses)
    if not np.array_equal(presses, np.eye(n, dtype=int)[pairs].sum(axis=1)):
        raise ValueError("Failed to recover the actual pairs")

    # Exact equality of mean positions in both rational coefficients of G.
    same = []
    for i, j in combinations(range(len(presses)), 2):
        delta = presses[i] - presses[j]
        if not np.any(delta @ odd) and not np.any(delta @ signed):
            same.append(int(np.count_nonzero(observed[i] != observed[j])))
    exchanged = presses.copy()
    exchanged[:, [0, 1]] = presses[:, [1, 0]]
    wrong = exchanged @ dq.reshape(n, -1)
    inside = presses @ di
    return dict(
        level=1,
        control=control,
        root=root,
        reverse=reverse,
        seed=seed,
        pilot=pilot_digest,
        sha256=traces.hexdigest(),
        stations=sites,
        receivers=q,
        sharp=[np.flatnonzero(row).tolist() for row in dp],
        chart=info,
        code=code,
        solo=solo,
        individual=individual,
        joint=joint,
        tests=len(pairs),
        held=target.size,
        changed=int(np.count_nonzero(target)),
        same_centre=same,
        swap_misses=int(np.count_nonzero(wrong != observed)),
        inside_misses=int(np.count_nonzero(inside != yi)),
    )


def survey(control=False):
    return [
        experiment(14130300, 12, True, control),
        experiment(14130301, 7, False, control),
    ]


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--control", action="store_true")
    print(json.dumps(survey(parser.parse_args().control), indent=2))
