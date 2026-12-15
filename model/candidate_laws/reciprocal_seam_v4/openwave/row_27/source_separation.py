"""Separate three possible charge histories from two unlabelled optical comparisons."""

from pathlib import Path
import json
import numpy as np

from . import early_pilot as early
from . import aperture_delay as d

OUT = Path(__file__).with_suffix(".json")
Q = np.array([[0.0, 0.0], [4 / 3, 0], [8 / 3, 4 / 3]])
WINDOWS = ((2, 2), (3, 3))


def design(probs):
    return np.vstack((np.kron(probs, np.eye(2)), (probs[:, None] * Q).ravel()))


def handoff(chart):
    """Each row of samples is a pair of late signed pilots and a free first difference."""
    rows = []
    for hg, hv in ((0, 0), (0, -4), (4, -4)):

        def signal(p1, p2):
            return d.drive(chart, 0, hg=hg, charge=hv, pilot=p1, stop=3) + d.drive(
                chart, 1, charge=0, pilot=p2, stop=3
            )

        x = signal(0, 0)
        u = (signal(1, 0) - signal(-1, 0)) / 2
        v = (signal(0, 1) - signal(0, -1)) / 2
        rows.append(
            [
                [float(u[i, n]), float(v[i, n]), float(x[i, n] - x[i, n - 1])]
                for i, N in WINDOWS
                for n in range(1, N + 1)
            ]
        )
    return np.array(rows)


def compare(reader, data, u, c):
    start = early.launch(reader, u, c)
    same, other = [early.stocks(start, k) for k in (1, 2)]
    trials = np.stack(((2 * same + other) / 3, other, (same + 2 * other) / 3))
    records = np.einsum("ij,jkl->ikl", trials, data)
    matrix = np.vstack([design(t) for t in trials[:2]])
    inv = np.linalg.inv(matrix)
    fit = inv @ np.vstack([r.T for r in records[:2]])
    predicted = design(trials[2]) @ fit
    return dict(
        initial=start,
        probabilities=trials.tolist(),
        measurements=records.tolist(),
        recovered_H8_H2_per_branch=fit.tolist(),
        max_error_gain=float(np.linalg.norm(inv, np.inf)),
        held_max_error=float(np.max(abs(predicted - records[2].T))),
    )


def report():
    chart, reader = d.field()
    data = handoff(chart)
    return dict(
        manifest_sha256=d.f.MANIFEST,
        arms={
            str((u, c)): compare(reader, data, u, c)
            for u, c in ((0, 0), (1, -2), (-1, -2))
        },
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
