"""Two adaptive field readings by reversible guide visits with a binary flag.

The recorded calculation works at the controlled-phase limit. No covariance
or Gaussian assumption enters the path propagation or pulse product.
"""

from pathlib import Path
import json
import numpy as np
from scipy.linalg import expm

from . import field_sequence as f
from . import turn_powers

OUT = Path(__file__).with_suffix(".json")
STEPS = (1, 2, 4, 8, 16, 32, 64, 128)
N = 8


def triple(theta):
    """Conjunction of left, right and the flag, from two-letter phases."""
    left, r, b = np.indices((2, 2, 2)).reshape(3, 8)
    h = np.kron(np.eye(4), np.array([[1, 1], [1, -1]]) / np.sqrt(2))
    x = h @ np.diag((-1) ** (left * b)) @ h
    d = np.diag(np.exp(0.25j * theta * r * (1 - 2 * b)))
    return np.diag(np.exp(0.5j * theta * left * r)) @ x @ d @ x @ d.conj().T


def returns(n, reverse=False):
    """Columns of actual reversed launches in the two full path bases."""
    size, tap = f.s.field.geometry(2 * n)
    paths = np.zeros((size, 2), complex)
    paths[tap : tap + 4] = f.s.field.PILOTS
    a, b = f.s.A, f.s.B
    if not reverse:
        a, b = a.conjugate(), b.conjugate()
    columns = []
    for _ in range(2 * n - 1):
        for shift in (1, 0):
            x = paths[shift : size - shift].reshape(-1, 2, 2)
            x[:] = a * x + b * x[:, ::-1]
        columns.append(np.kron(paths[:, 0], paths[:, 1]))
    return np.array(columns).T


def pulse(v, theta):
    """Product of one local interrogation at each appointment, in time order."""
    y = np.eye(v.shape[0] + 1, dtype=complex)
    for c, t in zip(v.T, theta, strict=True):
        z = y[0].copy()
        r = c.conj() @ y[1:]
        y[0] = np.cos(t) * z + 1j * np.sin(t) * r
        y[1:] += np.outer(c, (np.cos(t) - 1) * r + 1j * np.sin(t) * z)
    return y


def ideal(v, theta):
    h = np.zeros((len(v) + 1,) * 2, complex)
    h[1:, 0] = v @ theta
    h[0, 1:] = h[1:, 0].conj()
    return expm(1j * h)


def flags(a, b, c):
    """Continue each unnormalized branch and sum every possible sign."""
    launch = np.eye(len(a))[:, 0]
    rows = []
    for sign, next_operator in ((1, b), (-1, c)):
        live = (launch + sign * (a @ launch)) / 2
        for second in (1, -1):
            final = (live - 1j * second * (next_operator @ live)) / 2
            rows.append(float(np.vdot(final, final).real))
    return rows


def variation(p, q):
    return float(np.sum(np.abs(np.subtract(p, q))) / 2)


def compare(n, reverse=False):
    # An isometric change of simulation coordinates. The schedule uses only
    # reversible propagations, single-tap questions and the prescribed angles.
    v = np.linalg.qr(returns(n, reverse), mode="r")
    u, w = f.smears(n)
    profiles = [u, w, u + w]
    exact = flags(*(ideal(v, p) for p in profiles))
    rows = []
    for k in STEPS:
        actions = []
        for p in profiles:
            half = pulse(v, p / (2 * k))
            step = pulse(v[:, ::-1], p[::-1] / (2 * k)) @ half
            actions.append(np.linalg.matrix_power(step, k))
        prob = flags(*actions)
        rows.append(dict(rounds=k, probabilities=prob, tv=variation(prob, exact)))
    return dict(exact=exact, rounds=rows)


def source_control(n, copies):
    """A closed path and a single kick, on blank and sign-hidden drives."""
    v = np.linalg.qr(returns(n), mode="r")
    f1, g1 = f.smears(n) / np.sqrt(copies)
    a, b = ideal(v, f1), ideal(v, g1)
    loop = a @ b @ a.conj().T @ b.conj().T

    def frequencies(w):
        def mean(u):
            y = u[:, 0]
            return np.vdot(y, w @ y) ** copies

        blank = w[0, 0] ** copies
        driven = (mean(b) + mean(b.conj().T)) / 2
        return [float((1 + z.real) / 2) for z in [blank, driven]]

    return dict(copies=copies, closed=frequencies(loop), single=frequencies(a))


def report():
    x = compare(N)
    changed = compare(N, True)
    ref = f.script(f.measured(N, f.s.ordered(f.s.apparatus(2 * N))), 1)
    return dict(
        N=N,
        pairs=1,
        phase_limit=True,
        source_control=[source_control(N, m) for m in (1, 4, 16, 64, 256, 1024)],
        pulse_budget=turn_powers.bounds(STEPS[-1], N),
        forward=x,
        independent=ref,
        agreement=variation(x["exact"], ref),
        reversed=changed["exact"],
        changed=variation(x["exact"], changed["exact"]),
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
