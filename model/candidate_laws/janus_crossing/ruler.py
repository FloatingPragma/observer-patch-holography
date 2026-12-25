"""What a complete Janus Crossing book can tell about two launch signs."""

import json
from pathlib import Path

from . import contrast as c

RECORD = Path(__file__).with_name("ruler.json")
QUESTIONS = (*c.TESTS, c.BOTH)
CLASSES = {0: "-", 1: "x", 2: "y", 4: "z", 7: "F"}


def classify(singles, homes, t):
    """The readable questions form a subspace, so exactly two is impossible."""
    basis, hidden = c.calibrate(singles, homes, t)
    flags = sum(1 << j for j, q in enumerate(QUESTIONS) if c.witness(hidden, q) is None)
    return CLASSES[flags], basis, flags


def answers(streams, homes, t, basis, flags):
    remainder, launch = c.reduce_row(basis, c.column(streams, homes, t), 0)
    if remainder:
        raise ValueError("Uncalibrated reading")
    return tuple(
        c.parity(launch & q) if flags >> j & 1 else None
        for j, q in enumerate(QUESTIONS)
    )


def survey(singles, mixtures):
    """Read each address separately, then pool 13 and 16 on the same releases."""
    views = [(h,) for h in range(80)] + [c.RECEIVERS]
    rows = []
    correct = 0
    for t in range(12):
        labels = []
        for homes in views:
            kind, basis, flags = classify(singles, homes, t)
            labels.append(kind)
            for streams, (x, y) in mixtures:
                observed = answers(streams, homes, t, basis, flags)
                for answer, target in zip(observed, (x, y, x ^ y), strict=True):
                    if answer is not None:
                        assert answer == target
                        correct += 1
        rows.append("".join(labels[:-1]) + " " + labels[-1])
    return dict(correct=correct, prefixes=rows)


if __name__ == "__main__":
    reports = []
    for arm, expected in enumerate(json.loads(c.RECORD.read_text(encoding="utf-8"))):
        receipt, singles, mixed = c.measure(arm)
        assert receipt == expected
        reports.append(survey(singles, mixed))
    RECORD.write_text(json.dumps(reports, indent=2) + "\n", encoding="utf-8")
