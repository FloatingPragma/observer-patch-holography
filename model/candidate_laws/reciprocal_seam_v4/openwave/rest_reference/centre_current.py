"""One holder reads the centre of the two charged branches from sharp positions."""

import json
from pathlib import Path

import numpy as np

from . import branch_ratio as b

OUT = Path(__file__).with_suffix(".json")
PITCH = 0.04
NODES, WEIGHTS = np.polynomial.legendre.leggauss(6)
PITCHES = PITCH * np.sqrt((NODES + 1) / 2)
COEFF = PITCH**2 / 4 * WEIGHTS / PITCHES


def launch(field, q, two=False):
    c = b.CENTRE
    v = np.zeros((2 * c, 2 * c, 2), complex)
    rays = b.lines(field, q)[1].reshape(2, -1, 2)
    for x in range(-2 if two else 0, 2):
        v[c + x, c + x + b.OFFSETS] = np.exp(1j * (np.pi + q) * (x // 2)) * rays[x % 2]
    return v / np.sqrt(2) if two else v


def rate(v):
    return (abs(v[b.CENTRE]) ** 2).sum(axis=0)


def sample(field, q):
    v = launch(field, q)
    before = rate(v)
    tagged = v.copy()
    tagged[b.CENTRE] *= -1  # Averaging the two signs dephases lower position.
    for arm in (v, tagged):
        b.turn(arm, field, 0)
    after = rate(v)
    marked = (after + rate(tagged)) / 2
    return dict(
        q=q, before=before.tolist(), after=after.tolist(), marked=marked.tolist()
    )


def held(field, q):
    # Compare a direct signed current with the two-sweep phase observation on other copies.
    v = launch(field, q, True)
    b.turn(v, field, 0)
    left = rate(v)
    b.turn(v, field, 1)
    right = rate(v)
    raw = [b.ports(field, q, j) for j in range(2)]
    increments = []
    for row in raw:
        z = np.array(row["rates"]) * np.array(row["norms"]) @ b.Z.conj() / 4
        increments.append(-np.angle(z[2] / z[0]) / 2)
    return dict(
        **sample(field, q),
        actual_one=left.tolist(),
        actual_two=right.tolist(),
        ports=raw,
        centre=np.mean(increments),
    )


def integrate(samples, terminal):
    return (
        np.mean([np.subtract(row["before"], row[terminal]) for row in samples], axis=1)
        @ COEFF
    )


def report():
    panels = []
    for field in (-1, 0):
        sites, _, _ = b.source(field)
        records = [sample(field, q) for q in PITCHES]
        panels.append(
            dict(
                field=field,
                samples=records,
                prediction=integrate(records, "after"),
                dephased=integrate(records, "marked"),
                held=[held(field, q) for q in (PITCH, -PITCH)],
            )
        )
    return dict(
        manifest=b.sg.PIN, holder=sites[4], coefficients=COEFF.tolist(), panels=panels
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
