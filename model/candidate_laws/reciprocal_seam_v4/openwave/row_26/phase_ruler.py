"""A closed comparison of phase markers between the two Level 1 endpoints."""

from hashlib import sha256
import json
from math import asin, log, pi, sqrt
from pathlib import Path

import numpy as np

from . import patch_charge as c, prompt_balance
from ..row_27 import return_time
from ..rest_reference.eligible import require

OUT = Path(__file__).with_suffix(".json")
THETA = asin(0.75)
FREQ = [THETA, pi - THETA, pi - 2 * THETA]
STOPS = 8
ERROR = 1e-6


def design(n):
    angles = np.outer(n, FREQ)
    return 2 * np.column_stack((np.cos(angles), np.sin(angles)))


def trials(rho, sweep, sender, receiver):
    # The arms mark one ray by -i, 1 and +i. Read a fresh copy at each stop.
    readings = []
    for factor in (-1j, 1, 1j):
        pulse = c.a.IDENTITY + (factor - 1) * sender
        y = pulse @ rho @ pulse.conj().T
        row = []
        for _ in range(STOPS + 2):
            row.append(c.a.mean(y, receiver))
            y = sweep @ y @ sweep.conj().T
        readings.append(row)
    return np.array(readings).T


def line(readings):
    response = (readings[:, 2] - readings[:, 0]) / 2
    inverse = np.linalg.pinv(design(range(STOPS)))
    coeff = inverse @ response[:STOPS]
    require(
        np.max(np.abs(design(range(len(response))) @ coeff - response)) < 1e-12,
        "held stops",
    )
    return coeff[1] + 1j * coeff[4]


def panel(rho, sweep):
    ray = np.diag([1.0, 0.0, 0.0])
    ends = [np.kron(ray, c.a.PAIR), np.kron(c.a.PAIR, ray)]
    rows = [
        trials(rho, sweep, ends[i], ends[j])
        for i, j in [(0, 0), (0, 1), (1, 1), (1, 0)]
    ]
    z = [line(r) for r in rows]
    closed = z[1] * z[3] / (z[0] * z[2])
    require(min(map(abs, z)) > 0.00265, "unresolved carrier")
    return dict(
        rates=[r.tolist() for r in rows],
        carrier=[[float(v.real), float(v.imag)] for v in z],
        min_amplitude=float(min(map(abs, z))),
        closed_phase=float(np.angle(closed)),
    )


def run():
    paths = (prompt_balance.OUT, return_time.OUT)
    beam, echo = [json.loads(p.read_bytes()) for p in paths]
    require(beam["source"] == echo["source"] == c.a.check_chart(), "path")
    visits = c.a.layer_matrices()
    f = c.d.setup(visits)[0]
    branches = list(c.d.branches(f))
    banks = {}
    for key, w in (("reference", c.prepare()[1]), ("uniform", c.RANKS / 26)):
        rho = sum(p * b for p, b in zip(w, branches, strict=True))
        banks[key] = panel(rho, f)
        r = echo["terminal_by_wait"][key][0]
        require(
            r["wait"] == 0
            and r["counts"][-1] == 5
            and r["double_difference"][-1] > 0.02,
            "echo",
        )
    rows = np.linalg.pinv(design(range(STOPS)))
    amp_error = ERROR * sum(np.hypot(rows[1], rows[4]))
    phase = 4 * sum(asin(amp_error / b["min_amplitude"]) for b in banks.values())
    ref, alt = [sum(beam["trials"][key]["pooled_A_B"]) / 2 for key in banks]
    ref += 0.0003
    alt -= 0.0003
    bounds = {}
    for label, k in (
        ("reciprocal", sqrt(ref / alt)),
        ("product", sqrt(log(alt) / log(ref))),
    ):
        bounds[label] = (2 * k + k**-2) / 3
    return dict(
        source=beam["source"],
        inputs={p.name: sha256(p.read_bytes()).hexdigest() for p in paths},
        per_rate_error=ERROR,
        visits_per_sweep=2,
        radians_per_sweep=FREQ[1],
        trials=banks,
        phase_difference_error=float(phase),
        flight_difference_upper_if_direct=float(2 * phase / FREQ[1]),
        flight_ratio_lower_if_geometric=bounds,
        measured_area_ratio=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
