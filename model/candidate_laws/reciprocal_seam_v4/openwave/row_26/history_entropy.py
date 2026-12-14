"""Read the whole reference modular score using delays at 481 only."""

from fractions import Fraction
from functools import cache
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import schur

from . import single_history as h

OUT = Path(__file__).with_suffix(".json")
STOPS = list(h.QUIET)
HOLD = 8
SCALE = 10**9
NAMES = (
    "reference",
    "one_percent",
    "uniform",
    "second_harmonic",
    "same_triples",
    "odd_second_link",
)


@cache
def calibration():
    """Stationary line calibration. Rows are normalized line projectors."""
    states, (a, b) = h.family.inputs()
    plane, frame = np.linalg.eigh(h.family.o.mean_plane())
    frame = frame[:, plane > 1e-10]
    f = b @ a
    t, q = schur(frame.conj().T @ f @ frame, output="complex")
    lines = []
    for z in t.diagonal():
        if all(abs(z - u) > 1e-8 for u in lines):
            lines.append(z)
    assert len(lines) == 10
    columns = frame @ q
    returns = []
    costs = []
    for z in lines:
        v = columns[:, abs(t.diagonal() - z) < 1e-8]
        assert np.linalg.norm(f @ v - z * v) < 1e-12
        prob = np.trace(v.conj().T @ states["reference"] @ v).real / v.shape[1]
        assert np.linalg.norm(states["reference"] @ v - prob * v) < 1e-13
        costs.append(-np.log(prob))
        returns.append(h.signals(v @ v.conj().T / v.shape[1], (a, b)))
    return np.array(returns), np.array(costs)


def coefficients():
    """One entry for each of single_history.QUIET, including the intercept."""
    r, c = calibration()
    return np.linalg.solve(r[:, STOPS], c)


def measure(returns):
    """Unsubtracted score from a vector indexed by count, with R0 = 1."""
    return float(coefficients() @ np.asarray(returns)[STOPS])


def encode(x):
    return np.rint(np.asarray(x) * SCALE).astype(int).tolist()


def read():
    src = json.loads(h.OUT.read_bytes())
    assert src["receiver"] == 481
    raw = {k: src["trials"][k]["returns"] for k in NAMES}
    r, c = calibration()
    coef = coefficients()
    hold = np.linalg.solve(r[:, STOPS], r[:, HOLD])
    assert STOPS == src["stops"]
    active = np.array([float(Fraction(c)) for c in src["coefficients"]])
    assert max(abs(r[:, STOPS] @ coef - c)) < 1e-12
    baseline = np.array(raw["reference"]) / src["unit"]
    results = {}
    for name, data in raw.items():
        y = np.array(data) / src["unit"]
        error = y[HOLD] - hold @ y[STOPS]
        d = y - baseline
        accepted = name not in ("same_triples", "odd_second_link")
        assert (abs(error) < 1e-10) == accepted
        results[name] = dict(
            hold_residual=encode(error),
            modular_change=encode(measure(d)) if accepted else None,
            active_change=encode(np.pi / 2 * (active @ d[STOPS] - 4 * d[1]))
            if accepted
            else None,
        )
    return dict(
        chart=src["chart"],
        receiver=481,
        returns_sha256=sha256(
            json.dumps([src["unit"], raw], sort_keys=True).encode()
        ).hexdigest(),
        unit=SCALE,
        stops=STOPS,
        held=HOLD,
        modular_coefficients=encode(coef),
        held_coefficients=encode(hold),
        reference_score=encode(measure(baseline)),
        trials=results,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
