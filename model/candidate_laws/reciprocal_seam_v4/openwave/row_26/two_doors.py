"""Two-ended vacancy interrogation of a transferred nine-holder marginal."""

from fractions import Fraction
import json
from math import log
from pathlib import Path

import numpy as np

from . import return_clock as rc

OUT = Path(__file__).with_suffix(".json")
BLANK = np.array([10, 16, 1]) / 27
SWITCH = np.array([-2, 4, -2]) / 3
SINE = np.array([1, 0, -1]) * float(Fraction(1222993, 65994400))
A = log(2) / 3 + log(3) / 10
K = 3 * log(3) / 10


def sectors():
    """Normalized characters on the occupied order, lifted to its six permutations."""
    nu = np.array([[1, 1, 1], [1, 0, -0.5], [1, -1, 1]])
    which = [
        {0: 0, 2: 1, 3: 2}[sum(i != j for i, j in zip(a, b, strict=True))]
        for a in rc.ORDERS
        for b in rc.ORDERS
    ]
    return nu[:, which].reshape(3, 6, 6) / 6


def rates(u, cadence):
    """Columns are the pure symmetric, mixed and alternating responses."""
    block = np.linalg.matrix_power(u, cadence)
    doors = np.eye(24).reshape(4, 6, 24)[[0, 3]]
    projectors = doors.transpose(0, 2, 1) @ doors
    miss = (np.eye(24) - sum(projectors)) @ block
    hits = block.conj().T @ projectors @ block

    def read(op, door):
        return np.trace(sectors() @ (door @ op @ door.T), axis1=-2, axis2=-1).real

    data = {"return": read(hits[0], doors[0]), "through": read(hits[1], doors[0])}
    survival = np.eye(24)
    for _ in range(10):
        hits += miss.conj().T @ hits @ miss
        survival = survival + miss.conj().T @ survival @ miss
        miss = miss @ miss
    assert np.linalg.norm(miss) ** 2 < 1e-17
    data.update(
        eventual_I_to_V=read(hits[1], doors[0]),
        eventual_V_to_I=read(hits[0], doors[1]),
        summed_inspections=sum(read(survival, d) for d in doors),
    )
    return data


def gains(pair):
    """dZ = gains dot (return, through) for this pair of contrasts."""
    centre = np.array([[0.5, 0, -0.5], [-0.5, 1, -0.5]])
    return np.linalg.solve(
        centre @ np.stack([pair["return"], pair["through"]], axis=1),
        np.array([1.5 * A, 0.75 * K]),
    )


def report():
    homes, _, priorities = rc.registration()
    u = rc.ordered_gate()
    data = {n: rates(u, n) for n in (1, 2, 5)}

    def row(v):
        return dict(
            by_sector=v.round(11).tolist(),
            blank=round(float(v @ BLANK), 11),
            per_switch=round(float(v @ SWITCH), 11),
            per_sine=round(float(v @ SINE), 11),
        )

    return dict(
        release=rc.matched.n.reg.RELEASE,
        manifest_sha256=rc.matched.n.reg.DIGEST,
        homes=dict(zip("IGHV", homes, strict=True)),
        priorities=priorities,
        sectors=["symmetric", "mixed", "alternating"],
        inspections_every_n_sweeps={
            str(n): {key: row(v) for key, v in table.items()}
            for n, table in data.items()
        },
        dZ_gains_return_through=gains(data[2]).round(10).tolist(),
        dZ_per_sine=round(float(3 * A * SINE[0]), 11),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
