"""Forecast a direction dictionary and signed work using only the forced contacts."""

import json
from pathlib import Path
import sys

import numpy as np
from sympy import Matrix, Rational, eye, ones, sqrt, radsimp

from ...geometry import ball
from ...receipts import same
from .. import dipole
from ..energy_clock import weigh
from . import forced

OUT = Path(__file__).with_suffix(".json")


def predict(neighbours):
    size = len(neighbours)
    A = Matrix(size, size, lambda i, j: int(int(j) in neighbours[int(i)]))
    assert A == A.T and A * ones(size, 1) == 3 * ones(size, 1)
    L = 3 * eye(size) - A
    # Dimension of the slowest nonconstant space and all pairwise cosines.
    assert L.eigenvals() == {0: 1, 3 - sqrt(5): 3, 2: 5, 3: 4, 5: 4, 3 + sqrt(5): 3}
    band = (A - 3 * eye(size)) * (A - eye(size)) * A * (A + 2 * eye(size))
    projector = (band * (A + sqrt(5) * eye(size))) / (
        (sqrt(5) - 3) * (sqrt(5) - 1) * sqrt(5) * (sqrt(5) + 2) * 2 * sqrt(5)
    )
    projector = projector.applyfunc(lambda x: radsimp(x.expand()).expand())
    assert all(projector[i, i] == Rational(3, size) for i in range(size))
    directions = projector * Rational(size, 3)
    K = ones(size) / size
    green = (L + K).inv() - K
    assert L * green == eye(size) - K and green * ones(size, 1) == ones(size, 1) * 0
    potential = green[:, 13] - green[:, 0]
    return A, directions, potential, green


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    report = forced.verify()
    A, directions, potential, green = predict(report["neighbours"])
    # Hold the other measurements out of the inversion.
    _, neighbours, n = ball.bearings()
    assert report["neighbours"] == neighbours
    cosines = np.array(directions, dtype=float)
    np.testing.assert_allclose(cosines, n @ n.T, atol=1e-11, rtol=0)
    source = dipole.verify()["probes"]
    assert len(source["order"]) == 30 and len(source["routes"]) == 6
    assert {tuple(sorted(x)) for x in source["order"]} == {
        (i, j) for i in range(20) for j in range(i + 1, 20) if A[i, j]
    }
    for k, (i, j) in enumerate(source["order"]):
        signed = sum(
            row["costs"][k][0] - row["costs"][k][1] for row in source["routes"]
        )
        assert potential[i] - potential[j] == Rational(signed, 24)
    # The mean-potential rule fails on a single writing with circulation.
    short = weigh.verify()["cases"]["AA"]["active"]["A"]
    observed = Rational(weigh.credit(short["plus"]) - weigh.credit(short["minus"]), 4)
    predicted = green[0, 0] + green[1, 1] - 2 * green[0, 1]
    assert observed == 1 and predicted == Rational(19, 30)
    return dict(
        witness_count=report["distinct_witnesses"],
        angular_pairs=190,
        adjacent=str(directions[0, 1]),
        potential=list(map(str, potential)),
        matched_bills=len(source["order"]),
        single_write=[str(predicted), str(observed)],
    )


def verify():
    actual = collect()
    if not same(actual, json.loads(OUT.read_text())):
        raise ValueError("Predictions from the inferred map changed")
    return actual


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
