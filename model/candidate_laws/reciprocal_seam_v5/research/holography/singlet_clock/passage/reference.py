"""Additional local phase comparisons and an independent neutral-record reader."""

from itertools import product

import numpy as np

from . import pair, sampling, wave

WAITS = (1024, 137)


def report(grid):
    rng = np.random.default_rng(74672)
    runs = []
    for o in (0, 1):
        rho, kept = pair.bank(o)
        values = pair.trials(o, rho, waits=WAITS)
        runs.append([pair.draw(rng, grid, p, kept, 0) for p in values[:2]])
    return dict(version=pair.replay.VERSION, manifest=pair.route.lens.stream.PIN,
                base=pair.route.lens.BASE, path=list(pair.route.PATH),
                delays=list(pair.leading.DATES), waits=list(WAITS), runs=runs)


def histories():
    """Enumerate possible occupied positions, allowing every stay and return."""
    groups = wave.schedule().groups
    start = (7, 8)
    paths = {start: (1, [start])}
    earliest = {}
    for step in range(1, 21):
        next_paths = {}
        for (x, y), (n, history) in paths.items():
            options = {x: [x], y: [y]}
            for k in groups[(step-1) % 4]:
                ends = {k, k+1}
                if k >= 7 and len(ends.intersection(options)) == 1:
                    for j in ends.intersection(options):
                        options[j].append(2*k+1-j)
            for loc in product(*options.values()):
                assert loc[0] < loc[1]
                prior = next_paths.get(loc, (0, None))[0]
                next_paths[loc] = (prior+n, history+[loc])
        paths = next_paths
        for m in range(1, 10):
            target = 7+m, 8+m
            if m not in earliest and target in paths:
                n, path = paths[target]
                if n != 1:
                    raise ValueError("Earlier neutral checks can distinguish arrival histories")
                earliest[m] = path
    assert len(earliest) == 9
    return earliest


def neutral(history):
    """Report only the first neutral stretch between the two charges at a home."""
    start = history.index(True)
    gap = history.index(False, start)
    return history.index(True, gap)-gap


def local_records():
    return {m: [neutral([site in pair for pair in path]) for site in range(8, 8+m)]
            for m, path in histories().items()}


def monitors(m):
    """Keep the first occupation, following gap and next occupation at each station."""
    path = histories()[m]
    out = {}
    for site in range(8, 8+m):
        readings = [site in loc for loc in path]
        first = readings.index(True)
        again = readings.index(True, readings.index(False, first))
        out[site] = readings[1:again+1]
    return out


if __name__ == "__main__":
    sampling.reproduce("reference", report, write=True)
    print(local_records())
