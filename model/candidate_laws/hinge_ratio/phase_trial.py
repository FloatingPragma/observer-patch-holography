"""Synthesize and challenge a constant-strength clock. Records only at the reader."""

import json
from flint import fmpq as Q
import numpy as np
from ..hinge import law
from ..hinge.screen import Screen
from ..hinge_pairs import kernel as fixed
from . import kernel, frame, phase, books
from .agreement import switched


def execute(screen, opening, steps, root, control):
    data, trace = (fixed if control else kernel).release(screen, opening, steps, root)
    if control:
        for i, row in enumerate(data, 1):
            row *= Q(1, fixed.GAIN**i)
    return data, trace


def changed(screen, data):
    links = books.Links(screen, data[0])
    if not np.all(links.launch == 2):
        raise ValueError("Unexpected launch")
    net = np.zeros(screen.n_homes, dtype=object)
    result = []
    for row in data:
        out = links.align(row)
        net += (row * row - out * out).sum(axis=(1, 2))
        result.append(int(np.count_nonzero(net)))
    return result


def compare(screen, opening, root, control):
    data, trace = execute(screen, opening, 32, root, control)
    if any(changed(screen, data)) or np.any(data != data[:, :, :1]):
        raise ValueError("Unsteady transfer or unequal slots")
    checks = [phase.read(panel) for panel in data[:, :, 0, :].transpose(1, 0, 2)]
    disturbed = switched(screen, opening, [0])
    test, sha = execute(screen, disturbed, 4, root, control)
    return dict(
        sha256=trace,
        read=sum(n for n, _ in checks),
        margin=str(min(m for _, m in checks)),
        disturbed=sha,
        changed_square=changed(screen, test),
        changed_words=(test != data[:4]).any(axis=(2, 3)).sum(axis=1).tolist(),
    )


def sweep(control=False):
    results = []
    for level, root in enumerate((7, 0, 12)):
        s = Screen(level)
        seed = 14130324 + level
        first, pilot = execute(s, law.opening(s, seed), 1, root, control)
        b = frame.incoming(s, first[0])
        nullity, choices = frame.frames(b)
        if level == 0 and frame.direct(b) != choices:
            raise ValueError("Frame count differs")
        item = dict(
            level=level,
            root=root,
            seed=seed,
            pilot=pilot,
            control=control,
            nullity=nullity,
            count=len(choices),
        )
        if choices:
            item["switch"] = [i for i, v in enumerate(choices[0]) if v < 0]
            base = -np.sign(first[0, :, 0, :]).astype(np.int8)
            opening = switched(s, base, item["switch"])
            item.update(compare(s, opening, root, control))
        results.append(item)
    return results


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--control", action="store_true")
    print(json.dumps(sweep(parser.parse_args().control), indent=2))
