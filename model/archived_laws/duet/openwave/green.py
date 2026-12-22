"""Integrated response on two Duet clocks and a control for independent field channels."""

from fractions import Fraction
import json
from math import exp, sqrt
from pathlib import Path

import numpy as np

from .. import candidate as d
from ..receipts import same
from .field import real_flow
from .row_04.persistence import gap_check

RECEIPT = Path(__file__).with_suffix(".json")


def summed_response(laplacian, m, rates):
    """Sum the next 2^11 probes. Row i gives the answer starting at i."""
    h = np.diag(rates)
    k = np.linalg.solve(h + m * laplacian, h)
    law = rates / sum(rates)
    np.testing.assert_allclose(law @ k, law, atol=1e-12, rtol=0)
    # Remove the constant mode before taking powers to avoid accumulated roundoff.
    power = k - law[None, :]
    total = power.copy()
    for _ in range(11):
        total = total + power @ total
        power = power @ power
    return total


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    graph = d.graph()
    mesh, incidence, _ = graph
    n = mesh.n
    assert n == 20 and d.OFFER_WEIGHTS == (0.65, 0.25, 0.1)
    laplacian = incidence @ incidence.T
    assert np.all(np.diag(laplacian) == 3) and gap_check(laplacian) > 0
    distance, exact = real_flow(graph)
    resistance = np.array([float(Fraction(x)) for x in exact])[distance]
    p = exp(-d.BETA * (3 - d.GAMMA))
    z = exp(-d.BETA / 2)
    q = p * z
    assert q > 0.94
    m = p * q / 600
    held = summed_response(laplacian, m, np.full(n, 0.065 * q))
    fixed = np.empty_like(held)
    for i in range(n):
        rates = np.full(n, 0.065 * p)
        rates[i] = 0.065 * q
        fixed[i] = summed_response(laplacian, m, rates)[:, i]
    factor = n / (n - 1 + z)
    # Contrast two launches at the same receiver, then add the reciprocal read.
    examples = {}
    for label, response, scale in [("holder", held.T, 1.0), ("own", fixed, factor)]:
        delta = np.diag(response)[:, None] - response
        np.testing.assert_allclose((delta + delta.T) * p / (39 * scale), resistance, rtol=0, atol=1e-11)
        examples[label] = [
            round(float(delta[0, np.flatnonzero(distance[0] == r)[0]]), 10) for r in range(6)
        ]
    assert abs(examples["own"][-1] - examples["holder"][-1]) > 0.03
    contraction = 1 / (1 + Fraction(94, 100) * Fraction(3, 4) / 39)
    assert 2 * contraction**2049 / (1 - contraction) < Fraction(1, 10**12)

    # Simultaneous functions of one binary occupancy. No auxiliary field.
    indicator = np.arange(n) == 0
    x = (n * indicator.astype(int) - 1) / sqrt(n - 1)
    y = x**2 - 1
    np.testing.assert_allclose(y, (n - 2) / sqrt(n - 1) * x, atol=1e-12, rtol=0)
    centered = np.array([x**k - np.mean(x**k) for k in (1, 2, 4)])
    assert np.linalg.matrix_rank(centered, tol=1e-10) == 1
    fourth = Fraction((n - 1) ** 4 + n - 1, n * (n - 1) ** 2)
    assert fourth > 3
    # A second home can supply a linearly independent score.
    other = np.flatnonzero(distance[0] == 1)[0]
    extra = (n * (np.arange(n) == other).astype(int) - 1) / sqrt(n - 1)
    assert np.linalg.matrix_rank([x, extra]) == 2
    return dict(
        probes=2048,
        one_receiver_tail_upper=1e-12,
        reciprocal_cases=n * (n - 1) // 2,
        own_to_holder=round(factor, 12),
        readings_at_0=examples,
        normalized_reciprocal=exact,
        one_word_rank=1,
        two_home_rank=2,
        standardized_fourth=str(fourth),
    )


def verify():
    result = collect()
    if not same(result, json.loads(RECEIPT.read_text())):
        raise ValueError("Integrated response changed")
    return result


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
