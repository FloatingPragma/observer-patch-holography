"""Two local timing comparisons and a fixed-volume rank test."""

from hashlib import sha256
import json
from math import log, pi
from pathlib import Path

import numpy as np

from . import local_duration as l
from . import metric_response as m
from ...research.free_records.box import cli
from ...runner import check

EYE = l.EYE
PHI = pi / 12
WEIGHTS = np.array([3, 4]) / 7


def channel(u, phi, marked=False):
    """Two waits or two visits, read the control, then correct its second answer."""
    w = u[0, 0] ** 2 * EYE
    v = u @ u
    for a, b, correction in [
        (np.cos(phi), 1j * np.sin(phi), w),
        (1j * np.sin(phi), np.cos(phi), v),
    ]:
        parts = [a * w, b * v] if marked else [a * w + b * v]
        for op in parts:
            yield correction @ op / np.sqrt(2)


def send(rho, ops):
    return sum(op @ rho @ op.conj().T for op in ops)


def pilot(u, phi, j):
    # Different colours on the two selected holders. One extra analysing visit.
    start = l.a.WORDS.index((1, 2, 3))
    end = l.a.WORDS.index([(1, 3, 2), (2, 1, 3)][j])
    return float(sum(abs((u @ k)[end, start]) ** 2 for k in channel(u, phi)))


def run(rho, visits, angles, marked=False):
    f = visits[1] @ visits[0]
    out = []
    for k in (0, 1):
        here = rho if k else send(rho, [f])
        for u, phi in zip(visits, angles, strict=True):
            here = send(send(here, [u]), channel(u, phi, marked))
        out.append(send(here, [f]) if k else here)
    return np.stack(out)


def integer(rho, visits, j):
    # Replace the selected visit by two or none with waits to match the length.
    f = visits[1] @ visits[0]
    for n in (2, 0):
        a, b = visits
        if j == 0:
            a = np.linalg.matrix_power(a, n)
        else:
            b = np.linalg.matrix_power(b, n)
        u = b @ a
        yield np.stack([send(rho, [u @ f]), send(rho, [f @ u])])


def rates(states, visits):
    out = []
    for rho in states:
        trial = l.v.experiment(rho, visits)
        out.append([row["reference_and_tag"][-1] for row in trial])
    return np.array(out)


def estimate(rows, pilot_difference):
    # Shape: phase sign, delay, receiving arm, matched control and tag.
    p = 4 * (rows[..., 1] - rows[..., 0]) - 1 / 3
    return WEIGHTS @ (p[0] - p[1]) / pilot_difference


def trial(rho, j, visits):
    u = visits[j]
    flight = []
    for t in [PHI, -PHI]:
        angles = np.eye(2)[j] * t
        flight.append(rates(run(rho, visits, angles), visits))
    data = np.array(flight)
    contrast = [pilot(u, t, j) for t in [PHI, -PHI]]
    slope = estimate(data, contrast[0] - contrast[1])
    integer_rates = np.array([rates(z, visits) for z in integer(rho, visits, j)])
    np.testing.assert_allclose(estimate(integer_rates, 1), slope, atol=1e-13, rtol=0)
    return dict(
        pilot=contrast,
        receiver=data.tolist(),
        integer_tags=integer_rates[..., 1].tolist(),
        odd_derivatives=slope.tolist(),
    )


def read(mounted=False):
    raw = Path(m.__file__).with_suffix(".json").read_bytes()
    parent = json.loads(raw)
    check(m.read(mounted), parent)
    visits = l.a.layer_matrices()
    ref, _, hidden, _ = l.directions(visits)
    bank = {}
    for name, sign in (("hidden_plus", 1), ("hidden_minus", -1)):
        rho = ref + sign * l.STEP * hidden
        records = [trial(rho, j, visits) for j in range(2)]
        marked = [rates(run(rho, visits, [0, t], True), visits) for t in [PHI, -PHI]]
        np.testing.assert_allclose(*marked, atol=1e-13, rtol=0)
        untouched = rates(run(rho, visits, [0, 0]), visits)
        np.testing.assert_allclose(untouched[:, :, 1], 77 / 156, rtol=0, atol=1e-13)
        response = np.array([t["odd_derivatives"] for t in records]).T
        expected = parent["trials"][name]["adjacent_odd_cross"] / parent["g"]
        np.testing.assert_allclose(
            response, expected * np.array([[-0.75, 1], [1, -0.75]]), atol=1e-13, rtol=0
        )
        bank[name] = dict(
            controls_AB=records,
            marked_B_tags=np.array(marked)[..., 1].tolist(),
            entropy_derivative=(log(9 / 8) * response).tolist(),
        )
    return dict(
        **{
            k: parent[k] for k in ("release", "seed", "manifest_sha256", "holders", "g")
        },
        metric_response_sha256=sha256(raw).hexdigest(),
        phase_radians=PHI,
        preparation_counts=12,
        delay_weights=WEIGHTS.tolist(),
        receiver_pairs_AB=[12, 0],
        arrivals_after_probe=[3, 2],
        trials=bank,
        proper_volume=None,
        proper_area=None,
    )


if __name__ == "__main__":
    cli(read, __file__)
