"""Earliest local contrast on the six-holder guide and a two-way clock bound."""

from hashlib import sha256
import json
from math import cos, log1p
from pathlib import Path

import numpy as np

from .port_pulse import ANG
from ..row_26 import fourth_signal as f, six_radii as s

OUT = Path(__file__).with_suffix(".json")
SIGNS = (-1, 0, 1)


def gates(n, exchange=True):
    # A and B, one marker. The changed law sets the release angle to zero.
    ans = []
    for start in (1, 0):
        rows = np.arange(start, n - 1, 2)
        w = np.eye(n)[rows] - np.eye(n)[rows + 1]
        ans.append(np.eye(n, dtype=complex) - exchange * (1 + 1j) * w.T @ w / 2)
    return ans


def local(delta, site, ticks, extra=(), exchange=True, reference=1 / 3):
    """Changes from a tracial background. Start at the first inward contact."""
    n = len(delta)
    a, b = gates(n, exchange)
    result = []
    for sign in SIGNS:
        x = delta.astype(complex).copy()
        for t in range(ticks):
            if t == 0 or t in extra:
                z = np.exp(1j * ANG * (sign if t == 0 else 1))
                x[site] *= z
                x[:, site] *= z.conjugate()
            u = (b, a)[(site + t) % 2]
            x = u @ x @ u.conj().T
        result.append(reference + x[site, site].real)
    return np.array(result)


def decode(hits):
    (x, _, y), (u, v, w), (a, _, b) = hits[:3]
    outer = x - y
    middle = 2 * outer + 2 * (u + w - 2 * v) / (cos(ANG) - 1)
    core = 8 * (b - a) + outer + 4 * middle
    return np.array([outer, middle, core])


def arm(delta):
    # Inputs are fresh copies of the original, unprobed stationary trial.
    hits = np.stack([local(delta, 0, k) for k in (1, 3, 5, 7)])
    rates = decode(hits)
    widths = [
        local(delta, 2, 1),
        local(delta, 1, 3, extra=(1,)),
        local(delta, 0, 5),
    ]
    return dict(
        endpoint=hits.tolist(),
        inferred=rates.tolist(),
        central_windows=np.array(widths).tolist(),
        near_one_pulse=local(delta, 1, 3).tolist(),
        near_late=local(delta, 1, 4).tolist(),
        held_seven=[
            float(3 * (hits[2, 2] - hits[2, 0]) / 4),
            float(hits[3, 2] - hits[3, 0]),
        ],
    )


def clock(k):
    # In units of a steady sweep, allowing the entire sweep for each contact.
    # The comparison is repeated on two trials, so two endpoint errors enter.
    if k < 2:
        raise ValueError("need more than one intervening sweep")
    return 2 * log1p(2 / (k - 1))


def timed_tags(r, h, angle=np.pi / 4):
    """Effect for matching the *other* independently chosen tag, all inputs."""
    eye = np.eye(3)
    swap = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
    gate = np.cos(angle) * np.eye(9) + 1j * np.sin(angle) * swap
    effects = np.zeros((2, 9, 9), complex)
    for a in range(3):
        for b in range(3):
            # Pull a weak read back through both writers and the active link.
            left = (1 - h) * eye / 3 + h * np.diag(eye[b])
            right = (1 - h) * eye / 3 + h * np.diag(eye[a])
            for j, readout in enumerate([np.kron(left, eye), np.kron(eye, right)]):
                x = (gate.conj().T @ readout @ gate).reshape(3, 3, 3, 3)
                x = (1 - r) * x + r * np.einsum("ik,jl->ijkl", eye, x[a, :, a, :])
                x = (1 - r) * x + r * np.einsum("ik,jl->ijkl", x[:, b, :, b], eye)
                effects[j] += x.reshape(9, 9) / 9
    expected = (1 + 2 * r * h * np.sin(angle) ** 2) / 3
    assert np.max(abs(effects - expected * np.eye(9))) < 1e-14
    return [float(np.trace(x).real / 9) for x in effects]


def read():
    launches = dict(s.launches())
    cases = {k: arm(f.T * (rho - launches["dephased"])) for k, rho in launches.items()}
    # The matched diagonal control is stationary and every local phase
    # commutes with it. Check that result separately in the full basis.
    t = f.T
    rim = t * (launches["inner"] - launches["dephased"])
    return dict(
        chart=s.chart(),
        matched_sha256=sha256(f.OUT.read_bytes()).hexdigest(),
        amplitude=t,
        signs=list(SIGNS),
        endpoint_ticks=[1, 3, 5, 7],
        windows=[[290, 1], [291, 3], [288, 5]],
        cases=cases,
        shared_diagonal_hit=1 / 3,
        zero_exchange=local(rim, 0, 5, exchange=False).tolist(),
        two_way=dict(
            counts=[1, 2 * 2**20 + 1],
            blank=1 / 3,
            aligned=2 / 3,
            zero_exchange=1 / 3,
            weak_reset=1 / 64,
            weak_read=1 / 64,
            weak_hit=timed_tags(1 / 64, 1 / 64),
            weak_no_exchange=timed_tags(1 / 64, 1 / 64, 0),
            log_ratio_bound=clock(2**20),
        ),
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
