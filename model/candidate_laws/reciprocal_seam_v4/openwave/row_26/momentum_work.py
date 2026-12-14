"""Can a nonlinear momentum assignment reconcile current, energy and pressure?"""

from hashlib import sha256
import json
from pathlib import Path

import numpy as np

from . import mechanical_wall as wall, standing_strain as standing

OUT = Path(__file__).with_suffix(".json")


def mode_record(n, theta):
    """Fresh copies of one standing sweep eigenline, separately at each stop."""
    eye = np.eye(n)
    delta = np.diff(eye, axis=0)
    turns = [eye - (1 + 1j) * x.T @ x / 2 for x in (delta[1::2], delta[::2])]
    u = turns[1] @ turns[0]
    values, basis = np.linalg.eig(u)
    j = np.argmin(abs(values - np.exp(-1j * theta)))
    assert abs(values[j] - np.exp(-1j * theta)) < 1e-12
    z = np.zeros((729, 1), complex)
    z[3 ** np.arange(5, 5 - n, -1), 0] = basis[:, j]
    layers = [list(range(offset, n - 1, 2)) for offset in (1, 0)]
    hits = []
    for seq in ([], layers[0], layers[0] + layers[1]):
        hits.append((wall.SAME @ wall.terminal(wall.turn(z, seq)))[: n - 1])
    p = 1 - 2 * np.array(hits)
    assert np.max(abs(p[0] - p[2])) < 1e-12
    pressure = n * p[1, 0]
    score = pressure + 2 * (p[0, 1::2].sum() + p[1, ::2].sum())
    if n == 6:
        assert abs(score - wall.score(z)) < 1e-12
    return dict(matches=np.asarray(hits).tolist(), Q=float(score), S=float(pressure))


def group(k, v):
    return 2 * v / (1 - v * v) + 2 * np.arctanh(v), k + np.sin(k)


def conditional_energy(k, s):
    """In units of work, using the same spectral zero as the uniform mode."""
    q = 3 + np.cos(k)
    w = np.arccos((q - 2) / 2)
    return q - np.log(q) + s * (2 * np.sin(w) - w) + np.log(2) - np.pi / 2


def read():
    survey = json.loads(standing.OUT.read_bytes())
    modes = [
        [mode_record(row["n"], theta) for theta in row["angles"]["phases"]]
        for row in survey["runs"]
    ]
    k = np.array([r["k"] for r in survey["runs"]])
    v = np.array([r["current"] for r in survey["runs"]])
    g, h = group(k, v)
    y = np.array([r["pressure"] for r in survey["runs"]]) / v
    tests = {}
    for name, s in (("pair", 0), ("low", -1), ("high", 1)):
        x = y if s == 0 else np.array([row[(1 + s) // 2]["S"] for row in modes]) / v
        f = g + s * h
        gain = (f[0] - f[2]) / (x[0] - x[2])
        fit = f[2] + gain * (x[1] - x[2])
        tests[name] = dict(
            work_over_speed=x.tolist(),
            integrated_group=f.tolist(),
            scale_from_six=float(gain),
            predicted_middle=float(fit),
            middle_residual=float(f[1] - fit),
            conditional_energy=conditional_energy(k, s).tolist(),
        )
    return dict(
        chart=survey["chart"],
        standing_sha256=sha256(standing.OUT.read_bytes()).hexdigest(),
        pitch=k.tolist(),
        current=v.tolist(),
        modes=modes,
        tests=tests,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
