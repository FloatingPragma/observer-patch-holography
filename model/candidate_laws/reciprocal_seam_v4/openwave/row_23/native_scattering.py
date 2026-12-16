"""Predict the passage of a charged lower through a different colour by single flights."""

import json
from pathlib import Path

import numpy as np

from ...dynamics import RATE
from .mixed_probe import spin


OUT = Path(__file__).with_suffix(".json")
SIZE = 192
STEPS = 48
SCALES = (1, 0.5, 1.5, 2)
assert RATE == np.pi / 4
A = (1 - 1j) / 2
B = 1 - A


def packet(x, centre, width=12):
    """Difference of neighbouring copies of a tapered cell wave. Sum exactly zero."""
    f = np.zeros(SIZE, complex)
    u = spin(x)
    j = np.arange(width)
    taper = np.sin(np.pi * (j + 1) / (width + 1)) ** 2
    signal = (taper * (u / u.conjugate()) ** j)[:, None] * np.array([1, u])
    start = centre - width
    for i, s in ((0, 1), (2, -1)):
        f[start + i : start + i + 2 * width] += s * signal.ravel()
    return f / np.linalg.norm(f)


def primitive(f):
    # Left minus right, c on active links and -conj(c) elsewhere.
    diffs = np.where(np.arange(len(f) - 1) % 2, -B, A) * (f[1:] + f[:-1])
    if abs(f.sum()) > 1e-12:
        raise ValueError("compact primitive requires zero sum")
    part = np.r_[0, -np.cumsum(diffs)]
    part[np.flatnonzero(f)[-1] + 1 :] = 0
    return part


def pilots(x):
    f = packet(x, SIZE // 2 - 24)
    g = packet(-x, SIZE // 2 + 24)
    return np.stack((f, primitive(f), g, primitive(g)), axis=1)


def order(n, write):
    j = np.arange(n)
    pair = np.arange(write % 2, n - 1, 2)
    k = j.copy()
    k[pair], k[pair + 1] = pair + 1, pair
    return k, pair


def singles(waves, steps):
    for t in range(steps):
        k, _ = order(len(waves), t)
        waves = A * waves + B * waves[k]
    return waves


def flight(state, steps, contact=1):
    """Rows locate the 5. Columns locate the 2. A shared edge needs one turn."""
    for t in range(steps):
        k, i = order(len(state), t)
        x, y = state[i, i + 1], state[i + 1, i]
        nxt = A * state + B * state[k, :]
        nxt = A * nxt + B * nxt[:, k]
        np.fill_diagonal(nxt, 0)
        nxt[i, i + 1] = contact * (A * x + B * y)
        nxt[i + 1, i] = contact * (A * y + B * x)
        state = nxt
    return state


MENU = np.array([[1, 0], [0, 1], [1, 1], [1, 1j]], complex)
MENU[2:] /= np.sqrt(2)


def shape(f, F):
    mean = np.vdot(f, F).real
    part = F - mean * f
    width = np.linalg.norm(part)
    return mean, width, np.stack((f, part / width))


def coefficients(geometry, gamma):
    """Linear combination of product frequencies. No relative detector phases."""
    d, s, t = geometry
    target = np.array([d + 1j * gamma, -t, s, 0])
    controls = np.kron(MENU, MENU)
    columns = np.stack([np.outer(b, b.conj()).ravel() for b in controls]).T
    return np.linalg.solve(
        columns, np.outer(target, target.conj()).ravel()
    ).real.reshape(4, 4)


def solo_rates(left, right, steps):
    a = abs(singles((MENU @ left).T, steps)) ** 2
    b = abs(singles((MENU @ right).T, steps)) ** 2
    i, j = np.indices((len(a), len(a)))
    return np.stack(
        [a.T @ mask @ b for mask in ((0 < i - j) & (i - j <= 8), i - j > 8)]
    )


def paired_rates(left, right, steps, contact):
    # These four columns suffice by linearity for all sixteen launch preparations.
    columns = np.stack(
        [flight(np.outer(f, g), steps, contact) for f in left for g in right]
    )
    i, j = np.indices(columns.shape[1:])
    table = []
    for mask in ((0 < i - j) & (i - j <= 8), i - j > 8):
        selected = columns[:, mask]
        records = np.kron(MENU, MENU) @ selected
        table.append(np.sum(abs(records) ** 2, axis=1).reshape(4, 4))
    return np.stack(table)


def slope(geometry, ordinary, paired):
    """Coefficients of 1, gamma and gamma^2 in each residual."""
    zero, plus, minus = [coefficients(geometry, k) for k in (0, 1, -1)]
    return np.stack(
        [
            np.sum((paired - ordinary) * zero, axis=(1, 2)),
            np.sum(paired * (plus - minus) / 2, axis=(1, 2)),
            paired[:, 0, 0],
        ],
        axis=1,
    )


def calibrate(residual):
    return np.linalg.solve(residual[:, 1:], -residual[:, 0])


def predict(geometry, ordinary, paired, gamma):
    c = coefficients(geometry, gamma)
    free = np.sum(coefficients(geometry, 0) * ordinary, axis=(1, 2))
    weight = c[0, 0]
    used = np.ones((4, 4), dtype=bool)
    used[0, 0] = False
    held = (free - paired[:, used] @ c[used]) / weight
    c[0, 0] = 0
    return held, float(np.sum(abs(c)) / abs(weight))


def experiment(x):
    f, F, g, G = pilots(x).T
    m, s, left = shape(f, F)
    n, t, right = shape(g, G)
    geom = [float(m - n), float(s), float(t)]
    ordinary = solo_rates(left, right, STEPS)
    pair, changed = [paired_rates(left, right, STEPS, z) for z in (1, -1)]
    return geom, ordinary, pair, changed


def report():
    rows = []
    for x in SCALES:
        geom, ordinary, pair, changed = experiment(x)
        quad = slope(geom, ordinary, pair)
        if not rows:
            gamma, check = calibrate(quad)
        held, gain = predict(geom, ordinary, pair, gamma)
        fake, _ = predict(geom, ordinary, changed, gamma)
        rows.append(
            dict(
                x=x,
                pitch=float(np.angle(spin(x) ** 2)),
                packet=geom,
                single_pairs=ordinary.tolist(),
                released=pair.tolist(),
                residual=quad.tolist(),
                counts=pair[:, 0, 0].tolist(),
                prediction=held.tolist(),
                gain=gain,
                apparent_from_single_pitch=float(
                    2 * x * np.sqrt(1 / pair[:, 0, 0].sum() - 1)
                ),
                extra_sign_counts=changed[:, 0, 0].tolist(),
                extra_sign_prediction=fake.tolist(),
            )
        )
    return dict(
        holders=SIZE,
        writes=STEPS,
        crossing_gaps=["1..8", ">8"],
        gamma=float(gamma),
        square_check=float(check),
        rows=rows,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
