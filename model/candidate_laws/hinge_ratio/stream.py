"""An ordered instrument with no marker on the first arrival."""

from itertools import product
import json
from random import Random
from flint import fmpq as Q
from ..hinge import law
from ..hinge.screen import Screen
from . import blind, after, enclosure, phase_trial, patch
from .agreement import switched


def quantize(row, gain, error):
    unit = 1 << 25
    lanes = []
    for x in row:
        lo, hi = (
            int(((x + side * error) * gain * unit + Q(1, 2)).floor())
            for side in (-1, 1)
        )
        if hi - lo > 1:
            raise ValueError("Too many possible bins")
        lanes.append([Q(i, unit) for i in range(lo, hi + 1)])
    return list(product(*lanes))


def detect(table, first_two, stream):
    half = Q(1, 1 << 26)
    decisions = []
    for i, options in enumerate(stream):
        possible_quiet = False
        for row in options:
            matches = blind.decode(table, first_two, row, half)
            if any(k[1] == "quiet" for k in matches):
                possible_quiet = True
            else:
                decisions.append(dict(offset=i, matches=[list(k) for k in matches]))
        if not possible_quiet:
            return decisions
    return decisions + [None]


def survey(control=False, rotate=False):
    screen = Screen(3)
    seed, h = 14130335 + int(rotate), 63
    table = blind.catalogue(screen, h, turn=int(rotate))
    extended = after.extend(table, screen, h, int(rotate))
    rng = Random(seed + 900)
    pilot, sha = phase_trial.execute(screen, law.opening(screen, seed), 1, 0, control)
    base, _ = patch.prepare(screen, pilot[0], h, 10, turn=int(rotate))
    label = "fixed" if control else "ratio"
    sources = [(-1, None)] + [
        (s, d)
        for (d, name, s) in table
        if name == label and (not rotate or d in (4, 5))
    ]
    revisions = []
    trials = []
    for source, d in sources:
        opening = base if source == -1 else switched(screen, base, [source])
        if control:
            raw, digest = phase_trial.execute(screen, opening, 9, 0, True)
            err = Q(0)
        else:
            raw, digest, err = enclosure.release(screen, opening, 9)
        data = raw[:, h, 0]
        rows = [quantize(x, Q(rng.randrange(100, 201), 100), err) for x in data[2:]]
        decisions = detect(table, data[:2], rows)
        revised = detect(extended, data[:2], rows)
        if revised != decisions:
            revisions.append(dict(source=source, events=revised))
        trials.append(
            dict(
                source=source,
                distance=d,
                sha256=digest,
                wide=sum(len(r) > 1 for r in rows),
                events=decisions,
            )
        )
    return dict(
        control=control,
        level=3,
        seed=seed,
        home=h,
        pilot=sha,
        trials=trials,
        revisions=revisions,
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--control", action="store_true")
    parser.add_argument("--rotate", action="store_true")
    args = parser.parse_args()
    print(json.dumps(survey(args.control, args.rotate), indent=2))
