"""Can one change in flight time explain the Level 4 colour response?"""

from fractions import Fraction as F
from itertools import product
import json
from math import asin, sqrt
from pathlib import Path

import numpy as np

from ..row_26 import live_prompt, overlapping_balls, volume_control

m = live_prompt.echo
OUT = Path(__file__).with_suffix(".json")
UNIT = 10**10
ERR = F(301, 10**6)
WAIT = [F(2310, 100000), F(2897, 100000)]
TEST = F(26, 1000)


def packet(rho, i, j):
    """Use one ray of a common chart. Common rotations preserve the preparation."""
    rest = sum(rho[np.ix_(a, a)] for a in m.ROWS[i])
    ids = np.argsort(m.ROWS[i].ravel())
    delta = np.kron(np.diag([1, -0.5, -0.5]), rest)[np.ix_(ids, ids)]
    first = (i - (i > j)) % 2
    c = []
    for n in range(6):
        k = (first + n) % 2
        for edge in (k, k + 2):
            sw = m.SWAPS[edge]
            delta = delta + 1j * delta[sw]
            delta = (delta - 1j * delta[:, sw]) / 2
        c.append(np.trace(delta[np.ix_(m.ROWS[j][0], m.ROWS[j][0])]).real)
    assert abs(c[0]) < 1e-14 and min(c[1:]) > 0.003
    return [F(round(z * UNIT), UNIT) for z in c[1:]]


def reject(x, y):
    """Enclose all surviving nonnegative causal coefficients, allowing gain."""
    assert min(*x, *y) > ERR
    lo, hi = [], []
    for n, u in enumerate(y):
        upper = u + ERR - sum(lo[k] * (x[n - k] - ERR) for k in range(n))
        if upper < 0:
            # Margin in contrast units, before division by x[0].
            return [n + 2, int(-upper * UNIT)]
        lower = u - ERR - sum(hi[k] * (x[n - k] + ERR) for k in range(n))
        lo.append(max(F(0), lower / (x[0] + ERR)))
        hi.append(upper / (x[0] - ERR))
    return None


def classify(x, y):
    """Compare y_6/y_4 with the ratio for TEST, independent of positive gain."""

    def score(a, b, c, d, e):
        return e * ((1 - TEST) * b + TEST * a) - d * ((1 - TEST) * c + TEST * b)

    # Multiaffine. Check all five reported contrasts independently.
    scores = [
        score(
            *(v + w for v, w in zip([x[0], x[2], x[4], y[2], y[4]], eps, strict=True))
        )
        for eps in product([-ERR, ERR], repeat=5)
    ]
    return [float(min(scores)), float(max(scores))]


def delayed(x, p):
    return [(1 - p) * u + p * v for u, v in zip(x, [0, 0, *x[:-2]], strict=True)]


def read():
    paths = [live_prompt.OUT, m.refs.OUT, overlapping_balls.OUT, volume_control.OUT]
    prompt, _, balls, geo = [json.loads(f.read_bytes()) for f in paths]
    assert prompt["paths"][1] == [291, 290, 481, 483, 480]
    r = balls["controls"][0]
    lengths = [
        asin(sqrt(r["full"] * r["assigned_area_ratio"])) / sqrt(r["full"]),
        geo["trials"][-1]["proper_radius"] / geo["unit"],
    ]
    assert all(
        abs(x - 1 - 2 * float(p)) < 1e-5 for x, p in zip(lengths, WAIT, strict=True)
    )
    states, (a, _) = m.refs.model()
    after = [a @ r @ a.conj().T for r in states[:2]]
    packets = {}
    rows = []
    for row in prompt["comparisons"]:
        i, j = row["sender"], row["receiver"]
        prepared = after if row["first_contact_start"] else states[:2]
        x, y = [packet(s, i, j) for s in prepared]
        packets[i, j] = x, y
        for u, w in zip((x, y), row["launch_before_contact"][:2], strict=True):
            assert abs(u[0] - F(w, prompt["unit"])) < F(1, UNIT)
        low, high = [classify(x, delayed(x, p)) for p in WAIT]
        assert low[1] < 0 < high[0]
        rows.append(
            dict(
                sender=i,
                receiver=j,
                launch=row["first_contact_start"],
                reference=[int(z * UNIT) for z in x],
                uniform=[int(z * UNIT) for z in y],
                failures=[reject(x, y), reject(y, x)],
                wait_scores=[[round(k, 10) for k in s] for s in (low, high)],
            )
        )
    cross = []
    for i in range(3):
        x, y = packets[i, i + 2]
        X, Y = packets[i + 2, i]
        c = y[0] * X[1] + y[1] * X[0] - x[0] * Y[1] - x[1] * Y[0]
        e = sum(u[0] + u[1] for u in (x, y, X, Y)) * ERR + 4 * ERR**2
        cross.append([round(float(c), 10), round(float(e), 10)])
    return dict(
        inputs={f.name: m.source.digest(f) for f in paths},
        holders=prompt["paths"][1],
        elapsed=list(range(2, 7)),
        unit=UNIT,
        per_contrast_budget=float(ERR),
        packets=rows,
        cross_and_error=cross,
        control_wait_probabilities=list(map(float, WAIT)),
        control_length_targets=[round(x, 8) for x in lengths],
        threshold=float(TEST),
        measured_proper_radius=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
