"""Transfer the delayed discriminator between two prepared regular disks."""

from random import Random
import json
from flint import fmpq as Q
import numpy as np
from ..hinge import law
from ..hinge.packet_clock.field import unfold
from ..hinge.screen import Screen
from . import after, blind, enclosure, kernel, patch, phase_trial, stream
from .agreement import switched


def templates(screen, turn):
    coarse = Screen(2)
    original = unfold(screen, 63, 5)
    small = {v[:3]: int(h) for h, v in unfold(coarse, 15, 5).items()}
    target = {
        v[:3]: int(h) for h, v in unfold(screen, 63, 5, origin=(0, 0, 0, turn)).items()
    }
    pilot, digest = phase_trial.execute(
        coarse, law.opening(coarse, 14130338), 1, 0, False
    )
    base, _ = patch.prepare(coarse, pilot[0], 15, 5)
    result = {}
    transfers = []
    for src in (5, 10):
        point = original[src][:3]
        probe = switched(coarse, base, [small[point]])
        data, trace = kernel.release(coarse, probe, 5)
        if list(data[2, 15, 0]) != [Q(-62, 25), Q(18758, 20265), Q(-62, 25)]:
            raise ValueError("Different initial tie")
        words = np.roll(data[4, 15, 0], -turn)
        result[target[point]] = words
        transfers.append(
            dict(original=src, small=small[point], target=target[point], sha256=trace)
        )
    for a, b in (tuple(result.values()), tuple(reversed(list(result.values())))):
        if blind.compatible(a, Q(1, 1 << 25), b, Q(0)):
            raise ValueError("The fifth reading does not separate the sources")
    return result, dict(
        level=2, seed=14130338, home=15, pilot=digest, transfers=transfers
    )


def follow(events, rows, expected):
    """No source address, true gain, switch time or target law supplied."""
    if len(events) != 1 or events[0] is None:
        return None
    event = events[0]
    matches = event["matches"]
    if {tuple(k) for k in matches} != {(3, "ratio", h) for h in expected}:
        return matches
    index = event["offset"] + 2
    if index >= len(rows):
        return matches
    return [
        k
        for k in matches
        if any(
            blind.compatible(row, Q(1, 1 << 26), expected[k[2]], Q(0))
            for row in rows[index]
        )
    ]


def survey():
    s = Screen(3)
    seed, h, turn = 14130337, 63, 2
    table = after.extend(blind.catalogue(s, h, turn), s, h, turn)
    expected, calibration = templates(s, turn)
    rng = Random(seed + 900)
    pilot, sha = phase_trial.execute(s, law.opening(s, seed), 1, 0, False)
    base, _ = patch.prepare(s, pilot[0], h, 10, turn=turn)
    trials = []
    sources = [(-1, None)] + [(u, t) for t, name, u in table if name == "ratio"]
    for source, d in sources:
        opening = base if source == -1 else switched(s, base, [source])
        raw, digest, err = enclosure.release(s, opening, 9)
        data = raw[:, h, 0]
        rows = [
            stream.quantize(x, Q(rng.randrange(100, 201), 100), err) for x in data[2:]
        ]
        events = stream.detect(table, data[:2], rows)
        refined = follow(events, rows, expected)
        if source in expected and np.any(abs(data[4] - expected[source]) > err):
            raise ValueError("Transferred calibration failed")
        trials.append(
            dict(
                source=source,
                distance=d,
                sha256=digest,
                wide=sum(len(r) > 1 for r in rows),
                events=events,
                refined=refined,
            )
        )
    return dict(
        control=False,
        level=3,
        seed=seed,
        home=h,
        turn=turn,
        pilot=sha,
        calibration=calibration,
        trials=trials,
    )


if __name__ == "__main__":
    print(json.dumps(survey(), indent=2))
