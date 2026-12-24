"""What fails if the clock does not choose the incoming lane?"""

from collections import Counter
import json
from itertools import combinations
from flint import fmpq as Q
import numpy as np
from ..hinge.screen import Screen
from ..hinge import law
from . import patch, enclosure, phase_trial, patch_read, front
from .agreement import switched


def votes(templates, reports, error):
    decisions = []
    for i, (waves, reading) in enumerate(zip(templates, reports, strict=True)):
        gain = Q(i + 2, i + 3)
        decisions.append(
            [
                t
                for t, w in enumerate(waves[2:], 3)
                if patch_read.fits(gain * reading, w, gain * error)
            ]
        )
    count = Counter(x[0] for x in decisions if len(x) == 1)
    return decisions, [t for t, n in count.items() if n >= 2]


def absolute(waves, reading, error):
    return [
        [t, 3 - i - j]
        for t, p in enumerate(waves[2:], 3)
        for i, j in combinations(range(3), 2)
        if all(abs(reading[k] - p[k]) <= error for k in (i, j))
    ]


def experiment(control=False):
    screen = Screen(3)
    seed = 14130333
    centre = 63
    pilot, pilot_sha = phase_trial.execute(
        screen, law.opening(screen, seed), 1, 0, control
    )
    op, paths = patch.prepare(screen, pilot[0], centre, 10, distance=6, all_paths=True)
    if len(paths) != 6:
        raise ValueError("Wrong number of approaches")

    def run(opening):
        if not control:
            return enclosure.release(screen, opening, 6)
        data, trace = phase_trial.execute(screen, opening, 6, 0, True)
        return data, trace, Q(0)

    quiet, trace, error = run(op)
    witnesses = screen.across[centre]
    trials = []
    for path in paths:
        lane = int(np.flatnonzero(witnesses == path[1])[0])
        predicted, bound = front.forecast(screen, path, quiet[:2], error, control)
        data, sha, err = run(switched(screen, op, [path[-1]]))
        waves = patch_read.calibrate(data[:2, centre, 0], err, 9)
        clocks = [patch_read.calibrate(data[:2, h, 0], err, 9) for h in witnesses]
        if np.any(abs(data[:-1, centre, 0] - waves[:5]) > err):
            raise ValueError("Early reply changed")
        reading = data[-1, centre, 0]
        fit = patch_read.decode(waves, reading, err)
        measured = absolute(waves, reading, err)
        separate, agreed = votes(clocks, data[-1, witnesses, 0], err)
        pulse = reading - waves[5]
        if abs(pulse[lane] - predicted) > bound + err or any(
            abs(v) > err for j, v in enumerate(pulse) if j != lane
        ):
            raise ValueError("Path response differs")
        trials.append(
            dict(
                path=path,
                lane=lane,
                sha256=sha,
                predicted=str(predicted),
                bound=str(bound),
                pulse=str(pulse[lane]),
                fits=fit,
                absolute=measured,
                separate=separate,
                agreed=agreed,
            )
        )
    return dict(
        control=control,
        level=3,
        seed=seed,
        pilot=pilot_sha,
        quiet=trace,
        error=str(error),
        neighbours=witnesses.tolist(),
        trials=trials,
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--control", action="store_true")
    print(json.dumps(experiment(parser.parse_args().control), indent=2))
