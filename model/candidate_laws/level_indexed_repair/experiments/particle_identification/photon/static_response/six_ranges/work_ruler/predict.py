"""Use only bilateral squared ranges to predict payments on the separate catcher trial."""

from fractions import Fraction as Q
import gzip
from itertools import combinations
import json
from pathlib import Path
import runpy
import sys

from sympy import Matrix, diag, eye, ones, zeros

HERE = Path(__file__).resolve().parent
STATIC = HERE.parents[1]
BOOKS = runpy.run_path(str(STATIC / "read.py"))
N = 6
PAIRS = list(combinations(range(N), 2))
L = Matrix(N, N, lambda i, j: 2 if i == j else (-1 if (i - j) % N in (1, 5) else 0))


def squared(response):
    return {
        (i, j): response[i][i] + response[j][j] - response[i][j] - response[j][i]
        for i, j in PAIRS
    }


def infer(ranges):
    """No costs, absolute source readings, mounting labels or gain enter here."""
    d = zeros(N)
    for (i, j), value in ranges.items():
        d[i, j] = d[j, i] = value
    mean = ones(N) / N
    centre = eye(N) - mean
    gram = -centre * d * centre / 2
    effective = (gram + mean).inv() - mean
    exterior = zeros(N)
    for i, j in PAIRS:
        if L[i, j] == 0:
            exterior[i, j] = exterior[j, i] = -effective[i, j]
    for i in range(N):
        j, a, b = (i + 1) % N, (i + 3) % N, (i - 1) % N
        if exterior[a, b] <= 0:
            raise ValueError(
                "A non-neighbour pair lacks its positive boundary coupling."
            )
        exterior[i, j] = exterior[j, i] = (
            exterior[i, a] * exterior[j, b] / exterior[a, b]
        )
    edge_weights = {
        -effective[i, (i + 1) % N] - exterior[i, (i + 1) % N] for i in range(N)
    }
    if len(edge_weights) != 1 or min(edge_weights) <= 0:
        raise ValueError("The six ring edges disagree on the range unit.")
    (conductance,) = edge_weights
    for i in range(N):
        a, b = (i + 2) % N, (i + 4) % N
        exterior[i, i] = exterior[i, a] * exterior[i, b] / exterior[a, b]
    loss = [sum(exterior.row(i)) / conductance for i in range(N)]
    if any(v <= 0 or v > 1 for v in loss):
        raise ValueError("Inferred leakage outside the passive range.")
    response = (L + diag(*loss)).inv()
    gain = 1 / conductance
    recovered = squared(response.tolist())
    if any(gain * recovered[p] != ranges[p] for p in PAIRS):
        raise ValueError("The proposed branches do not recover the range panel.")
    return gain, tuple(loss), response


def forecast(response, pair, source):
    # At an absorbing target one unit is collected. At all other stations
    # the same full-turn balance holds; these two boundary values fix the solution.
    return tuple(response.extract(pair, pair).inv() * response.extract(pair, [source]))


def load(name):
    with gzip.open(HERE / name) as f:
        return json.load(f)


def from_survey(level):
    archive = load(f"survey{level}.json.gz")
    # This checks both sides of the transfers and restoration. Only the 15
    # four-term totals cross the reader boundary into infer().
    _, response, doses = BOOKS["read_records"](archive, {"changed": (0, 1, 3)})
    panel = squared(response["changed"])
    gain, loss, inferred = infer(panel)
    answer = (*forecast(inferred, (0, 3), 5), *forecast(inferred, (4, 5), 1))
    other_gain, other_loss, other = infer({p: Q(7, 5) * v for p, v in panel.items()})
    assert (gain, other_gain) == (1, Q(7, 5))
    assert (other_loss, other) == (loss, inferred)
    assert inferred.tolist() == response["changed"]
    altered = dict(panel)
    altered[0, 3] += Q(1, 100)
    try:
        infer(altered)
    except ValueError:
        pass
    else:
        raise AssertionError("A changed pair failed to trip the common-unit control.")
    return tuple(map(Q, answer)), tuple(map(Q, loss)), doses["changed"]


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Run with assertions and no arguments.")
    for level in (1, 202):
        answer, loss, doses = from_survey(level)
        print(
            level,
            "saving per source grant:",
            *map(str, answer),
            "losses:",
            *map(str, loss),
            "survey doses:",
            doses,
        )
