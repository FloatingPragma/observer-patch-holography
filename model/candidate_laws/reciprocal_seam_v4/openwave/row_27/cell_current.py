"""Two local marker currents and an independent fixed-settings reconstruction."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import dispersion_survey as d

OUT = Path(__file__).with_suffix(".json")
AXES = d.RAYS[1], d.RAYS[2], d.RAYS[0]  # X, Y, Z


def symbol(k):
    a = (1 - 1j) / 2
    b = 1j * a
    cross = np.array([[a, -b * np.exp(-1j * k)], [-b * np.exp(1j * k), a]])
    return 1j * cross @ np.array([[a, b], [b, a]])


def modes(k):
    u = symbol(k)
    _, basis = np.linalg.eigh((u.conj().T - u) / (2j))
    return basis.T  # columns as rays, negative then positive phase branch


def stops(gates, k, ray, source=None):
    """Single-site colour-2 probabilities at sites 1 through 4, then sign."""
    state = gates[0].conj().T @ d.launch(k, ray)
    rows = []
    for u in gates[1:]:
        p = abs(u @ state) ** 2
        blank = np.full(6, 1 / 3)
        if source is not None:
            blank += d.T * (u @ source @ u.conj().T).diagonal().real
        change = d.H * (p - 1 / 6)
        rows.append(np.column_stack((blank - change, blank + change))[1:5])
    return np.array(rows)


def decode(raw):
    f = (raw[:, :, 1] - raw[:, :, 0]) / (2 * d.H) + 1 / 6
    n = f[0, 1] + f[0, 2]
    return (f[1] - f[0]) * [-1, 1, -1, 1] / n


def tomography(gates, k):
    """Three fixed inputs. Recover the stationary axis from terminal projections."""
    a, _, aba = gates
    local = [stops(gates, k, ray) for ray in AXES]
    back = [
        [
            d.report(
                aba,
                0 * d.s.EYE,
                a.conj().T @ d.launch(k, ray),
                np.r_[0, 0, target, 0, 0],
            )
            for ray in AXES
        ]
        for target in AXES
    ]
    r = np.array([[6 * d.signal(pair) - 1 for pair in row] for row in back])
    axis = (r - r.T)[[2, 0, 1], [1, 2, 0]]
    axis /= np.linalg.norm(axis)
    current = axis @ np.array([decode(x) for x in local])
    return dict(local=np.asarray(local).tolist(), back=back, positive=current.tolist())


def branch(gates, k, ray):
    raw = stops(gates, k, ray)
    return dict(hits=raw.tolist(), current=decode(raw).tolist())


def read():
    survey = json.loads(d.OUT.read_bytes())
    gates = d.visits(survey["chart"])
    # Hold 288 out for B. Keep the common phase, irrelevant to hit probabilities.
    a = gates[0]
    b = d.s.T[4] @ d.s.T[2]
    held = a, b @ a, a @ b @ a
    rows = []
    for band in survey["records"]:
        for k in (band["calibration"]["k"], -band["calibration"]["k"]):
            rows.append(
                dict(
                    k=k,
                    derivative=d.stencil(k, survey["transfer"])["speed"],
                    branches=[branch(gates, k, ray) for ray in modes(k)],
                    fixed_inputs=tomography(gates, k),
                )
            )
    return dict(
        chart=survey["chart"],
        survey_sha256=sha256(d.OUT.read_bytes()).hexdigest(),
        signed_strength=d.H,
        source_strength=d.T,
        pitches=rows,
        held_288_pi_over_two=[branch(held, np.pi / 2, ray) for ray in modes(np.pi / 2)],
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
