"""Hide the source, law, group number and gain of one local triple."""

from flint import fmpq as Q
from random import Random
import json
import numpy as np
from ..hinge import law
from ..hinge.screen import Screen
from . import blind, patch, enclosure, phase_trial
from .agreement import switched


def survey(control=False):
    s = Screen(3)
    h, seed = 63, 14130334
    table = blind.catalogue(s, h)
    rng = Random(seed + 900)
    # Same error supplied on both laws at all distances, even on exact reports.
    limit = 2 * enclosure.radius(s.n_homes, 9, 1 << 96)
    pilot, sha = phase_trial.execute(s, law.opening(s, seed), 1, 0, control)
    base, _ = patch.prepare(s, pilot[0], h, 10)

    def run(opening, steps):
        if not control:
            return enclosure.release(s, opening, steps)
        raw, digest = phase_trial.execute(s, opening, steps, 0, True)
        return raw, digest, Q(0)

    quiet, digest, error = run(base, 9)
    if np.any(
        abs(
            quiet[2:, h, 0] - np.stack([table[t, "quiet", -1][0] for t in range(3, 10)])
        )
        > error
    ):
        raise ValueError("Quiet calibration differs")
    silent = {}
    trials = []
    for key in table:
        d, name, source = key
        if name == "quiet":
            result = blind.decode(table, quiet[:2, h, 0], quiet[d - 1, h, 0], limit)
            silent[str(d)] = [list(k) for k in result]
            continue
        if (name == "fixed") != control:
            continue
        data, trace, err = run(switched(s, base, [source]), d)
        if np.any(abs(data[:-1, h, 0] - quiet[: d - 1, h, 0]) > err + error):
            raise ValueError("Early change")
        actual = data[-1, h, 0]
        expected, radius = table[key]
        if np.any(abs(actual - expected) > err + radius):
            raise ValueError("Pulse forecast failed")
        gain = Q(rng.randrange(100, 201), 100)
        matches = blind.decode(table, data[:2, h, 0], gain * actual, limit)
        if key not in matches:
            raise ValueError("True preparation rejected")
        trials.append(
            dict(
                distance=d,
                source=source,
                sha256=trace,
                matches=[list(k) for k in matches],
            )
        )
    return dict(
        control=control,
        level=3,
        seed=seed,
        home=h,
        pilot=sha,
        quiet=digest,
        error=str(limit),
        silent=silent,
        trials=trials,
    )


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--control", action="store_true")
    print(json.dumps(survey(parser.parse_args().control), indent=2))
