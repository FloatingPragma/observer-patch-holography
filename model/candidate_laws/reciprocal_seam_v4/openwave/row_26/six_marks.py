"""Six terminal marks remove arbitrary independent offsets at both ends of an interval."""

from hashlib import sha256
from math import pi
from pathlib import Path
import json

import numpy as np

from . import signed_marks as s
from . import gate_ratio
from ..row_27 import cone_ray
from . import shell_readout as shell

OUT = Path(__file__).with_suffix(".json")
A = s.MARKS[:3]
B = s.MARKS[3:]
MATRIX = np.array(
    [
        [-24, -60, 84, 60, 0, -60, -36, 60, -24],
        [3, -45, 42, 15, 0, -15, -18, 45, -27],
        [138, -525, 387, 45, 0, -45, -183, 525, -342],
    ]
)
HOLD = np.array([2, -5, 3, -3, 8, -5, 1, -3, 2])


def interval(left, right, x, weights):
    """Velocity quadrature, all x in the common interior of the nine intervals."""
    assert left < min(x) and max(x) < right
    return float(np.dot((x - left) * (right - x), weights) / (right - left))


def infer(y):
    flat = np.asarray(y).ravel().copy()
    flat[4] = 0
    held = -HOLD @ flat / 8
    m, e, p = MATRIX @ flat
    return np.array([m, e, p / 16]), float(held)


def apertures(n, stops, prob):
    x = s.ORIGIN + stops / n
    weights = pi * s.read(n, prob["blank_chance"], np.asarray(prob["agree"])) / n
    return np.array([[interval(a, b, x, weights) for b in B] for a in A])


def from_launch(n, b, shift):
    stops, d = s.trials(b, n, shift)
    return apertures(n, stops, d)


def prediction(r, moments):
    """Vacuum-subtracted entropy derivative on a centred static cap in the field chart."""
    m, e, p = moments
    q = (1 - r * r) ** 0.5
    return 2 * pi / r * (e - q * (p + m / 4))


def summarize(y):
    est, held = infer(y)
    return dict(
        # The middle item is the held-out measurement.
        scores_over_2pi=y.tolist(),
        moments=est.tolist(),
        middle_prediction=held,
        entropy_predictions=[prediction(r, est) for r in shell.RIMS],
        eta_times_strength=est[1] / 4,
    )


def exterior(energy):
    """All geometric predictions are first derivatives multiplied by the same unknown area gain."""
    u, _, v = shell.RIMS
    price = energy / 4
    return dict(
        volume=pi * energy * shell.shell(u, v),
        inward=[price / r**2 for r in shell.RIMS],
        interval_ratio=[price * gate_ratio.clock(r) for r in (u, v)],
        **{key: price * value for key, value in cone_ray.slopes().items()},
    )


def report():
    raw = s.OUT.read_bytes()
    rows = []
    for row in json.loads(raw)["pulses"]:
        n = row["sweeps_per_unit"]
        stops = np.arange(row["first_stop"], row["last_stop"] + 1)
        y = apertures(n, stops, dict(blank_chance=row["empty"], agree=row["agreement"]))
        scores = summarize(y)
        energy = scores["moments"][1]
        rows.append(
            dict(
                width=row["width"],
                n=n,
                **scores,
                cost_per_absolute_agreement_error=4
                * n
                * sum(s.ORIGIN + stops / n)
                / row["empty"] ** 2,
                conditional_exterior_times_eta=exterior(energy),
            )
        )
    # Moving the release centre by 1/32 changes E while preserving the flat cost.
    moved = [
        dict(shift=t, **summarize(from_launch(s.BASE, s.p.WIDTHS[0], t)))
        for t in (-1 / 32, 1 / 32)
    ]
    return dict(
        scope="Inferred pulse moments on two-pair sign data. The angular field and scalar time calibration are supplied.",
        sign_record_sha256=sha256(raw).hexdigest(),
        field_reference_sha256=sha256(shell.OUT.read_bytes()).hexdigest(),
        earlier=A.tolist(),
        later=B.tolist(),
        two_endpoint_sensitivity=float(sum(abs(MATRIX[1]))),
        measured=rows,
        moved=moved,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
