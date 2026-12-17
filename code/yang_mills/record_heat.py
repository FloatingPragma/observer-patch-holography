"""Infer a delayed SU(3) square comparison from equal-time character means.

The generator, spectrum and ground vector are absent from the predictor.
Only the synthetic record producer uses a finite trial preparation.
The finite character fits are numerical diagnostics, not a lower gap bound.
"""

import json
from collections import defaultdict
from decimal import Decimal as D
from decimal import localcontext
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np

ROOT = Path(__file__).parent
RECORD = ROOT / "receipts" / "heat_square_input.json"


def labels(n):
    return [(p, j - p) for j in range(n + 1) for p in range(j + 1)]


def casimir(p, q):
    return D(p * p + q * q + p * q + 3 * (p + q)) / 3


def neighbours(p, q, dual=False):
    for i, j in ((1, 0), (-1, 1), (0, -1)):
        a, b = (p + j, q + i) if dual else (p + i, q + j)
        if min(a, b) >= 0:
            yield a, b


def products(vector, cut):
    """Return chi_(p,q) times the input in character coordinates.

    Solve the fundamental tensor-product identity degree by degree.
    All operations here use integer multiplicities.
    """
    out = {(0, 0): vector}
    for p, q in labels(cut)[1:]:
        parent = (p - 1, q) if p else (p, q - 1)
        other = set(neighbours(*parent, dual=not p)) - {(p, q)}
        v = defaultdict(int)
        for a, c in out[parent].items():
            for b in neighbours(*a, dual=not p):
                v[b] += c
        for x in other:
            for b, c in out[x].items():
                v[b] -= c
        out[p, q] = {b: c for b, c in v.items() if c}
    return out


def simulate_file(cut=20):
    """Synthetic equal-time input. The full trial vector stays on this side."""
    import weak_square as square

    v, _ = square.candidates(2)
    v = {a: v[a] + v[a[::-1]] for a in v}
    norm = sum(x * x for x in v.values())
    series = products(v, cut)
    means = {
        f"{p},{q}": str(Fraction(sum(v.get(b, 0) * z for b, z in vec.items()), norm))
        for (p, q), vec in series.items()
        if p >= q
    }
    return {
        "source": "Synthetic character means on one SU(3) square, g=1/2. The real trial preparation is symmetrized under charge conjugation. No time-displaced readings.",
        "electric_coefficient": "1/2",
        "maximum_degree": cut,
        "means": means,
    }


def read(data):
    obs = {}
    for label, value in data["means"].items():
        p, q = map(int, label.split(","))
        obs[p, q] = obs[q, p] = Fraction(value)
    if obs[0, 0] != 1 or set(obs) != set(labels(data["maximum_degree"])):
        raise ValueError("Missing means or invalid normalization")
    return obs, Fraction(data["electric_coefficient"])


@lru_cache(None)
def fusion(cut):
    channels = labels(cut)[1:]
    full = labels(2 * cut)
    idx = {x: i for i, x in enumerate(full)}
    table = []
    for a in channels:
        row = products({a[::-1]: 1}, cut)
        table.append([[(idx[k], v) for k, v in row[b].items()] for b in channels])
    return table


def triangular(chol, v):
    out = []
    for i, row in enumerate(chol):
        out.append(
            (v[i] - sum(a * b for a, b in zip(row[:-1], out, strict=True))) / row[-1]
        )
    return out


def whiten(noisy, loss, cross):
    # Rare character directions have tiny variance. Whiten before rounding
    # to binary64, without taking the difference of two rounded Grams.
    chol = []
    for i, row in enumerate(noisy):
        a = triangular(chol, row)
        pivot = row[i] - sum(x * x for x in a)
        if pivot <= 0:
            raise ArithmeticError("Noisy Gram is singular or insufficiently resolved")
        chol.append(a + [pivot.sqrt()])
    tmp = [triangular(chol, row) for row in loss]
    a = np.array([triangular(chol, row) for row in zip(*tmp, strict=True)], float)
    b = np.array(triangular(chol, cross), float)
    return a, b, min(row[-1] ** 2 for row in chol)


def decimal(x):
    return D(x.numerator) / D(x.denominator)


def fit(obs, electric, cut, steps, lag=Fraction(1, 4), digits=55):
    if cut < 1 or steps < 1 or lag <= 0 or electric <= 0:
        raise ValueError("Positive cut, steps, lag and electric cost required")
    with localcontext() as ctx:
        ctx.prec = digits
        delta = decimal(Fraction(lag)) / steps
        heat = decimal(Fraction(electric)) * delta / 2
        tags = labels(2 * cut)
        means = [decimal(obs[a]) for a in tags]
        d = [(-heat * casimir(*a)).exp() for a in tags]
        noise = [a * b for a, b in zip(d, means, strict=True)]
        gram, noisy, loss = [], [], []
        for i, row in enumerate(fusion(cut), 1):
            g = [
                sum(means[k] * m for k, m in cell) - means[i] * means[j]
                for j, cell in enumerate(row, 1)
            ]
            a = [
                sum(noise[k] * m for k, m in cell) - noise[i] * noise[j]
                for j, cell in enumerate(row, 1)
            ]
            gram.append(g)
            noisy.append(a)
            loss.append([(x - d[i] * d[j + 1] * g[j]) / delta for j, x in enumerate(a)])
        # Probe chi_10 + chi_01, centered by the covariance.
        cross = [d[i] * (row[0] + row[1]) for i, row in enumerate(gram, 1)]
        var = sum(gram[i][j] for i in (0, 1) for j in (0, 1))
        matrix, projected, pivot = whiten(noisy, loss, cross)
    rates, v = np.linalg.eigh((matrix + matrix.T) / 2)
    eig = 1 - float(delta) * rates
    if rates[0] <= 0 or eig[-1] < -1e-7:
        raise ArithmeticError("Posterior contraction failed")
    prediction = ((v.T @ projected) ** 2 @ (eig ** (steps - 1))) / float(var)
    return {
        "cut": cut,
        "steps": steps,
        "repair_rate": float(rates[0]),
        "lag": float(prediction),
        "smallest_pivot": float(pivot),
    }


def report():
    obs, electric = read(json.loads(RECORD.read_text()))
    return {
        "scope": "Finite character projection on synthetic equal-time means. Calibrated lag 1/4 in lattice units. Neither infinite volume nor a certified spectral enclosure.",
        "fits": [
            fit(obs, electric, cut, steps)
            for cut in (1, 2, 4, 6, 10)
            for steps in (4, 64, 1024, 16384, 262144)
        ],
        "haar_control": fit(
            {k: Fraction(k == (0, 0)) for k in obs}, electric, 4, 262144
        ),
        "half_electric_control": fit(obs, electric / 2, 6, 262144),
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
