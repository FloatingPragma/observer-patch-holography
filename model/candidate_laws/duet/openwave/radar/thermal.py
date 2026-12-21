"""A fresh gate with the same one-question readiness as a thermal triplet."""

from functools import cache
import json
from math import exp

import numpy as np

from ... import candidate as law
from . import forced, generate

PORTS = (1, 4, 6)
SITES = (2, 9, 18, 13)
D = generate.P
Z = exp(-law.BETA / 2)
OMEGA = 3 / (exp(3 * law.BETA) + 2 * exp(2 * law.BETA))


@cache
def lottery():
    """Match the independently recovered map to the actual directed offer weights."""
    links = np.asarray(json.loads(forced.OUT.read_text())["neighbours"])
    assert tuple(links[0]) == PORTS
    _, homes, kind, side = generate.table()
    transfers = np.flatnonzero(kind == "reserve")
    edges = np.zeros((20, 20))
    for k in transfers:
        u, v = homes[k, :2]
        if side[k]:
            u, v = v, u
        edges[u, v] += 1
    assert (edges[np.arange(20)[:, None], links] == 2).all()
    assert (edges.sum(axis=1) == 6).all() and np.array_equal(edges, edges.T)
    assert (homes == 0).any(axis=1).sum() == 165
    return edges


def moments(b, clock):
    """Raw E[1(receipt h) T**k | launch i] indexed by k, i, h. Ports are 1,4,6."""
    if b not in SITES or clock not in ("ready", "questions"):
        raise ValueError("Unknown thermal placement or sender clock")
    gates = np.full(20, D)
    gates[b] = OMEGA
    W = Z * np.outer(gates, gates) * lottery()
    L = (np.diag(W.sum(axis=1)) - W)[1:, 1:]
    ends = np.eye(19)[:, np.array(PORTS) - 1]
    R = W[1:, 0, None] * ends
    m = 165 * (D if clock == "ready" else 1)
    # Exclude successful returns from continuation. Count each once at receipt.
    C = m - W[1:, 0, None]
    P = np.linalg.solve(L, R)
    first = np.linalg.solve(L, R + C * P)
    second = first + 2 * np.linalg.solve(L, C * first)
    result = np.stack([ends.T @ x for x in (P, first, second)])
    np.testing.assert_allclose(result[0].sum(axis=1), 1, rtol=0, atol=2e-14)
    np.testing.assert_allclose(result, result.transpose(0, 2, 1), rtol=2e-14)
    np.testing.assert_allclose(result[1].sum() / 3, 19 * m / (6 * Z * D**2), rtol=2e-14)
    return result


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    # The ready filter maps each thermal preparation to a common multiple
    # of identity, both at the floor and with the spare.
    sim = generate.opening(0)
    rho = np.exp(-law.BETA * np.array([0.0, 1.0, 1.0]))
    rho /= rho.sum()
    for site, price in [(1, 1), (0, Z)]:
        p, _ = sim.readiness_amplitudes(sim.store_levels(site))
        np.testing.assert_allclose(p[:3] * rho, OMEGA * price / 3, atol=1e-15, rtol=0)
        np.testing.assert_allclose(p[3:], D * price, atol=1e-15, rtol=0)
    report = {}
    for b in SITES:
        ready = moments(b, "ready")
        questions = moments(b, "questions")
        P = ready[0]
        np.testing.assert_array_equal(P, questions[0])
        residual = ready[1] - D * questions[1] - (1 - D) * (P - P @ P)
        assert abs(residual).max() < 1e-12
        np.testing.assert_allclose(
            ready[1:].sum(), D**2 * questions[1:].sum(), rtol=2e-14
        )
        report[str(b)] = dict(
            ready=ready.tolist(),
            questions=questions.tolist(),
            residual=float(abs(residual).max()),
        )
    return report


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
