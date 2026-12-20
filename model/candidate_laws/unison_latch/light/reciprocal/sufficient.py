"""Test sufficiency on the 40 controlled histories of L1 929."""

from collections import defaultdict
import json
from pathlib import Path
import numpy as np

from ....unison_reply import packet
from ..refinement import read
from . import radial, regional_work, reservoir

OUT = Path(__file__).with_suffix(".json")


def observations(words, lo, hi, close):
    """At 8 and 11 only. The three columns here are 63, 61 and 68."""
    return (tuple(words.flat), tuple(lo[:2] > hi[:2])), close[-1]


def targets(i, t, h):
    """Scores being predicted, using the full archived calibration."""
    y = regional_work.record_scores(i, t, h)
    return np.array(
        [
            list(regional_work.regional(y, a, b, p).values())
            for a in (0.40, 0.58)
            for b in (1.0, radial.BETA)
            for p in ("distributed", "midpoint")
        ]
    )


def decode(calibration, orient, close):
    a, b = calibration[orient][0], calibration[orient][1]
    if abs(close - a) == abs(close - b):
        raise ValueError("ambiguous close")
    return int(abs(close - b) < abs(close - a))


def report():
    rows = []
    panel = defaultdict(dict)
    columns = None
    for _, (i, t, h) in reservoir.load():
        slot, _ = radial.frames(i)
        np.testing.assert_array_equal(slot[11, t["lab"][0, 11]], [63, 61, 68])
        if slot[9, 37] != 7 or slot[10, 11] != 68:
            raise ValueError("exterior offer changed")
        if set.intersection(*(set(i["faces"][j]) for j in (9, 37, 10, 11))) != {18}:
            raise ValueError("wrong corner")
        w = read.words(i)[0]
        if w[11, 2] not in (10, 40):
            raise ValueError("expected a quiet close at 68")
        (position,) = [k for k in reservoir.POSITIONS if w[k, 0] // 27 == 1]
        key, c = observations(
            w[[8, 11]], *(t[k][0, [63, 61, 68]] for k in ("lo", "hi", "close"))
        )
        sign = int(t["lo"][0, 7] > t["hi"][0, 7])
        orient = key[1]
        if position == 9:
            panel[orient][sign] = float(c)
        if columns is None:
            columns = list(
                regional_work.regional(
                    regional_work.record_scores(i, t, h), 0.4, 1.0, "distributed"
                )
            )
        rows.append((position, key, c, sign, targets(i, t, h)))

    if len(panel) != 4 or any(set(p) != {0, 1} for p in panel.values()):
        raise ValueError("missing calibration")
    coarse = defaultdict(list)
    refined = {}
    margins = []
    for position, key, c, sign, score in rows:
        bit = decode(panel, key[1], c)
        if bit != sign:
            raise ValueError("missed outside orientation")
        if position != 9:
            margins.append(abs(c - sum(panel[key[1]].values()) / 2))
        coarse[key].append(score)
        if position in (9, 5, 21):
            if (key, bit) in refined:
                raise ValueError("duplicate training value")
            refined[key, bit] = score

    held = []
    for position, key, c, _, score in rows:
        if position in (33, 69):
            pred = refined[key, decode(panel, key[1], c)]
            held.append(float(abs(pred - score).max()))
    spreads = np.max([np.ptp(a, axis=0) for a in coarse.values()], axis=(0, 1))
    return dict(
        receipt=packet.digest(reservoir.BOOK),
        calibration={
            "".join(map(str, map(int, k))): [p[0], p[1]]
            for k, p in sorted(panel.items())
        },
        held_orientations=len(margins),
        min_margin=float(min(margins)),
        words_and_orientations=len(coarse),
        with_one_bit=len(refined),
        held_regional_panels=len(held),
        max_error=max(held),
        max_unresolved={k: float(x) for k, x in zip(columns, spreads, strict=True)},
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
