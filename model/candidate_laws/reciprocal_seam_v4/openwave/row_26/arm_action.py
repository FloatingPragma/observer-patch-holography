"""Compare the local action current with a separate two-pair scan and joint signs."""

from functools import cache
import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from . import single_stop as s

OUT = Path(__file__).with_suffix(".json")
OVERLAP = 1 / sqrt(8)


@cache
def operators():
    _, f, _, _ = s.d.forms(s.d.SIZE)
    return csr_matrix(f), csr_matrix(4 * s.d.hermitian(f))


def responses(x):
    """x contains only the occupied columns before dividing by the blank amplitude."""
    f, w = operators()
    y = f @ x
    return [float(-np.vdot(x, step).imag) for step in ((f @ y.T).T, y, w @ y)]


def optimal(stop):
    """Sharp positive score on this two-dimensional span. Requires coherent projection."""
    history = s.d.evolution(stop)
    e, t = [history[i][:, 0] for i in (360, 362)]
    return (e + np.exp(-1j * pi / 4) * t) / (sqrt(2) * (1 + OVERLAP))


def trial(name, idx, g):
    scan = s.signs(idx, g)[0] / s.d.N
    records = []
    for stop in s.d.STOPS:
        x = s.packet(idx, g, stop)
        joint, bare, weighted = responses(x)
        readout = s.measure(x)
        k = -sum(readout["scores"][0]) / readout["blank"]
        sign = s.d.recover(s.d.readings(x), stop)["price"] / s.d.N
        records.append(
            dict(
                stop=stop,
                p_blank=readout["blank"],
                joint_signs=sign,
                E_signs=k,
                joint_action=joint,
                E_identity=bare,
                E_weighted=weighted,
                positive_two_tap_control=float(
                    np.linalg.norm(optimal(stop).conj() @ x) ** 2
                ),
            )
        )
    return dict(name=name, scan=scan, records=records)


def report():
    idx = np.arange(360, 363)
    rows = [
        trial(label, idx, np.array([1, 0, sign]) / sqrt((1 + sign * sign) * pi))
        for label, sign in (("single", 0), ("plus", 1), ("minus", -1))
    ]
    for name, pieces in s.CASES:
        rows.append(
            trial(name, *s.d.source(1 / 160 if name == "narrow" else 1 / 80, pieces))
        )
    return dict(
        scope="M/N on prepared real pulse trains. Calculated expectations after blank division. The positive control uses the two-tap span only.",
        overlap=OVERLAP,
        minimum_worst_error=(0.5 - OVERLAP) / 2,
        rows=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
