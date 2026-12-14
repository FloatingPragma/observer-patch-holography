"""Shared-face action, a directed current and two diagonal echoes on Level 3."""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from . import flux_pair as f
from ..row_27 import four_clocks as clocks

OUT = Path(__file__).with_suffix(".json")
# Launch, receiver, blind neighbour, seam, sign of the receiver on that seam.
PORTS = [
    (47, 7, 41, 129, -1),
    (7, 47, 39, 155, 1),
    (7, 41, 39, 124, 1),
    (47, 39, 127, 470, -1),
]
TRIALS = {**f.TRIALS, "reverse": (1, 2)}


def step(lap, m, q, p):
    p = p - lap @ q / 3
    return q + m[:, None] * p, p


def gains(g, lap, m):
    rows = []
    for sender, face, blind, seam, sign in PORTS:
        assert g["curl"][seam, face] == sign == -g["curl"][seam, blind]
        assert clocks.STATIONS[face] in g["seams"][seam]
        q = np.zeros((len(m), 2))
        q[sender] = [0.1, -0.1]
        q, p = step(lap, m, q, 0 * q)
        assert not p[blind].any()
        raw = p[face] @ [5, -5]
        wire = sign * (g["curl"][seam] @ q @ [5, -5])
        rows.append(
            dict(
                launch=sender,
                face=face,
                blind=blind,
                seam=seam,
                flux=float(raw),
                electric=float(wire),
                gain=float(wire / raw),
            )
        )
    return rows


def diagonal(lap, m, i, j, source):
    # Same unobserved source in the four arms. Signed receiver at the sender.
    p = np.tile(source[:, None], (1, 4))
    q = np.zeros_like(p)
    q[i] = [0.1, -0.1, 0.1, -0.1]
    signals = []
    for _ in range(4):
        q, p = step(lap, m, q, p)
        q[j, :2] += p[j, :2]
        signals.append(p[i] @ [5, -5, -5, 5])
    np.testing.assert_allclose(signals[:3], 0, atol=1e-13, rtol=0)
    return float(signals[3])


def recover(r, s, z, u, v):
    # Separate terminal squares of fluxes 7 and 47 and electric seam 170.
    cross = (u * u * r + v * v * s - z) / (2 * u * v)
    inv = np.array([[3, 3], [6, -3]])
    t = inv @ [[r, cross], [cross, s]] @ inv.T
    return np.array([t[0, 0], t[1, 1], t[0, 1]])


def experiment(g, lap, slopes, factor):
    m = 1 / (3 * g["area"])
    m[7] *= factor
    cal = gains(g, lap, m)
    u, v, w, t = [r["gain"] for r in cal]
    prediction = (t - w + 2 * (u - v)) / 9
    rays = g["curl"][f.SEAMS].T @ np.array([[1, 1], [1, -1]])
    echoes = []
    for source in [np.zeros(len(m)), *rays.T]:
        ac = diagonal(lap, m, 47, 41, source)
        bd = diagonal(lap, m, 39, 7, source)
        assert abs(np.sqrt(ac) - np.sqrt(bd) - prediction) < 1e-13
        echoes.append([ac, bd])

    results = {}
    for name, (prob, size) in TRIALS.items():
        p = g["curl"][f.SEAMS].T @ np.array([[1, 1], [size, -size]])
        q = 0 * p
        for _ in range(2):
            q, p = step(lap, m, q, p)
        # Blank subtraction leaves the displacement moments, even for a
        # fair common sign unknown to the receiver.
        r, s, z = np.vstack([p[7], p[47], g["curl"][170] @ q]) ** 2 @ [prob, 1 - prob]
        moments = recover(r, s, z, u, v)
        results[name] = dict(
            excess_squares=[float(i) for i in (r, s, z)],
            moments=moments.tolist(),
            action_7_47=[float(u * r / 2), float(v * s / 2)],
            current_47_to_7=float((v * v * s - u * u * r) / 2),
            launch_slopes=(slopes @ moments).tolist(),
        )
    return dict(
        drift_factor_7=factor,
        calibrations=cal,
        diagonal_root_difference=prediction,
        echoes_blank_same_opposite=echoes,
        observations=results,
    )


def read():
    src, g, *_ = f.cm.chart_data()
    raw = f.OUT.read_bytes()
    radar = clocks.OUT.read_bytes()
    base = json.loads(raw)
    assert src == json.loads(radar)["source"]
    assert src["manifest_sha256"] == base["manifest_sha256"]
    assert g["seams"][170].tolist() == [118, 124]
    c = csr_matrix(g["curl"])
    lap = (c.T @ c).tocsr()
    assert lap[7, 47] == -2
    slopes = np.array([x["coefficients"] for x in base["caps"]])
    return dict(
        source=src,
        flux_pair_sha256=sha256(raw).hexdigest(),
        four_clocks_sha256=sha256(radar).hexdigest(),
        registered=experiment(g, lap, slopes, 1),
        changed_drift=experiment(g, lap, slopes, 2),
        proper_range=None,
        hilbert_stress=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2, allow_nan=False))
