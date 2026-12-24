"""Timestamp a pulse and test the pure retiming alternative."""

import json
from flint import fmpq as Q
import numpy as np
from ..hinge import law
from ..hinge.screen import Screen
from . import patch, front, enclosure, phase_trial, patch_read
from .agreement import switched


def experiment(level, control=False, turn=0):
    s = Screen(level)
    seed = 14130329 + turn if turn else 14130325 + level
    h, radius = {2: (15, 5), 3: (63, 10), 4: (192, 16)}[level]
    pilot, pilot_sha = phase_trial.execute(s, law.opening(s, seed), 1, 0, control)
    end = (7, 9)[turn - 1] if turn else radius
    op, path = patch.prepare(s, pilot[0], h, radius, turn, end)
    lane = int(np.flatnonzero(s.across[h] == path[1])[0])
    traces = []
    reports = []
    for opening in (op, switched(s, op, [path[-1]])):
        if reports:
            predicted, uncertainty = front.forecast(
                s, path, calibration, error, control
            )
        if control:
            data, digest = phase_trial.execute(s, opening, end, 0, True)
            error = Q(0)
            exact = digest
        else:
            data, digest, error = enclosure.release(s, opening, end)
            exact = None
            if level == 2:
                baseline, exact = phase_trial.execute(s, opening, end, 0, False)
                if np.any(abs(baseline - data) > error):
                    raise ValueError("Exact execution left enclosure")
        if not reports:
            calibration = data[:2].copy()
        reports.append(data[:, h, 0].copy())
        traces.append(dict(sha256=digest, exact=exact))
    quiet, test = reports
    reference = patch_read.calibrate(test[:2], error, radius)
    if np.any(abs(quiet - reference[:end]) > error):
        raise ValueError("Undisturbed clock changed")
    if np.any(abs(test[:-1] - reference[: end - 1]) > error):
        raise ValueError("Premature change")
    observation = test[-1]
    matches = patch_read.decode(reference, observation, error)
    innovation = observation - reference[end - 1]
    if abs(predicted - innovation[lane]) > uncertainty + error:
        raise ValueError("Independent transmission prediction missed")
    if any(abs(x) > error for i, x in enumerate(innovation) if i != lane):
        raise ValueError("Another lane changed at the front")
    return dict(
        level=level,
        seed=seed,
        control=control,
        pilot=pilot_sha,
        path=path,
        lane=lane,
        turn=turn,
        window=radius,
        predicted=str(predicted),
        uncertainty=str(uncertainty),
        detector=front.finite(reference, observation, error),
        traces=traces,
        error=str(error),
        pulse=str(innovation[lane]),
        separation=str(patch_read.separation(observation, error)),
        matches=matches,
    )


def survey(control=False):
    return [experiment(level, control) for level in (2, 3, 4)] + [
        experiment(3, control, turn) for turn in (1, 2)
    ]


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--control", action="store_true")
    print(json.dumps(survey(parser.parse_args().control), indent=2))
