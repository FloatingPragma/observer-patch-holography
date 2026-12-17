"""Eight-seat survival effects of H and Y on separate World fork 204 deliveries."""

import json
from pathlib import Path

import numpy as np

from . import material_rate as m

OUT = Path(__file__).with_suffix(".json")
SEATS = ("H", "Y")
PREFIX = 15
SCALE = 1 << 30
LOG = np.log(2 * 4096 / 1e-6)
SLACK = 1e-6


def columns():
    """DBACXZUT rows. Centre d,b,z then plus d,b,z immediately after exposure."""
    return np.hstack([m.probe.radii.register(k)[0] for k in ("centre", "plus")])


def effects():
    """E[observer, n-1] for n successive misses, H then Y, shape (2,23,8,8)."""
    occ, gates, periods, _, _ = m.probe.hardware()
    launch = gates[8] @ (occ[:, 8, None] * occ[:, :8])
    step = periods[True][0]
    out = np.empty((2, m.DEADLINE, 8, 8), dtype=complex)
    for j in range(2):
        v = launch
        for n in range(m.DEADLINE):
            v = step @ v
            v[occ[:, 8 + j] == 1] = 0
            out[j, n] = v.conj().T @ v
    return (out + out.conj().swapaxes(-2, -1)) / 2


def survival(e, rho):
    """All probabilities for one normalized post-exposure eight-seat input."""
    return np.einsum("...ij,ji->...", e, rho).real


def tail_weights(a, e):
    """Rows H16..23, Y16..23. Inputs are 1, H1..15, Y1..15."""
    v = np.linalg.qr(a[:, [0, 1, 2, 3, 5]])[0]
    r = v.conj().T @ e @ v
    early = np.vstack([np.eye(5).reshape(1, -1), r[:, :PREFIX].reshape(-1, 25)])
    late = r[:, PREFIX:].reshape(-1, 25)
    return np.rint((late @ np.linalg.pinv(early)).real * SCALE).astype(np.int64)


def forecast(w, prefix):
    """The two prefix banks each start with count N and end with misses through 15."""
    assert prefix.shape == (2, PREFIX + 1)
    n = int(prefix[0, 0])
    assert n > 0 and n == prefix[1, 0] and np.all(prefix >= 0)
    freq = -np.diff(prefix, append=0) / n
    assert np.all(freq >= 0)
    score = np.cumsum(w[:, 1:].reshape(len(w), 2, PREFIX) / SCALE, axis=2)
    score = np.pad(score, ((0, 0), (0, 0), (1, 0)))
    mu = (freq * score).sum(axis=2)
    spread = np.ptp(score, axis=2)
    var = (freq * (score - mu[:, :, None]) ** 2).sum(axis=2)
    u = np.sqrt(LOG / (2 * n))
    upper = (var + (u + u * u) * spread**2).sum(axis=1)
    return w[:, 0] / SCALE + mu.sum(axis=1), upper, spread.max(axis=1)


def temporal(w, banks, size, mode):
    captures = {b["observer"]: b for b in banks if b["change"] == mode}
    replies = []
    errors = []
    for label in ("plus", "minus"):
        survivors = np.array([captures[s][label + "_survivors"] for s in SEATS])
        assert np.all(survivors[:, 0] == size)
        result = forecast(w, survivors[:, : PREFIX + 1])
        replies.append(result)
        errors.append(
            np.max(abs(result[0] - survivors[:, PREFIX + 1 :].ravel() / size))
        )
    (a, u, r), (b, v, s) = replies
    t = np.arange(2)[:, None] * (m.DEADLINE - PREFIX) + np.array(m.STOPS) - PREFIX - 1
    delta = a[t] - b[t + 1]
    band = np.sqrt(2 * LOG * (u[t] + v[t + 1]) / size) + 2 * LOG * np.maximum(
        r[t], s[t + 1]
    ) / (3 * size)
    return {
        "mode": mode,
        "max_tail_error": round(float(max(errors)), 8),
        "forecast_contrasts": delta.round(8).tolist(),
        "band": (band + 2 * SLACK + 2e-8).round(8).tolist(),
    }


def report():
    held = json.loads(m.OUT.read_bytes())
    assert tuple(held["homes"]) == tuple(m.probe.HOMES)
    a, e = columns(), effects()
    w = tail_weights(a, e)
    tail = [
        temporal(w, held["banks"], held["completed_per_sign"], k)
        for k in ("load", "transfer")
    ]
    rows = []
    for b in held["banks"]:
        observer, mode = b["observer"], b["change"]
        i = SEATS.index(observer)
        errors = []
        differences = []
        for sign, label in ((1, "plus"), (-1, "minus")):
            x = 8 + sign
            y = x if mode == "load" else 8 - sign
            weights = np.array([x, x, 2 * (16 - x), y, y, 2 * (16 - y)]) / 64
            rho = (a * weights) @ a.conj().T
            prediction = survival(e[i], rho)
            observed = (
                np.array(b[label + "_survivors"][1:]) / held["completed_per_sign"]
            )
            errors.append(float(np.max(abs(prediction - observed))))
            if mode == "load":
                d, z = a[:, 3], a[:, 5]
                c = (z + sign * 1j * d) / np.sqrt(2)
                weights[[3, 5]] -= 7 / 64
                alternative = (a * weights) @ a.conj().T + 7 / 32 * np.outer(
                    c, c.conj()
                )
                differences.append(survival(e[i], alternative))
        row = {"observer": observer, "mode": mode, "max_error": round(max(errors), 10)}
        if differences:
            n = np.array(m.STOPS)
            row["coherent_contrasts"] = (
                (differences[0][n - 1] - differences[1][n]).round(10).tolist()
            )
        rows.append(row)
    return {
        "manifest": held["manifest"],
        "extract": held["extract"],
        "homes": held["homes"],
        "appointments": m.DEADLINE,
        "stops": list(m.STOPS),
        "banks": rows,
        "prefix": PREFIX,
        "tail": tail,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
