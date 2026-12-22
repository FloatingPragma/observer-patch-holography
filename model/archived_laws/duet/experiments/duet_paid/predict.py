"""Calculate receiver forecasts from reported prices and the contact book alone."""

from functools import cache
from math import sqrt

import numpy as np

from model.candidate_laws.duet.openwave.calorimeter import audit


@cache
def contacts():
    edges = audit.layout()[0]
    adj = np.array(
        [
            sorted(j for a, b in edges for i, j in [(a, b), (b, a)] if h == i)
            for h in range(20)
        ]
    )
    idx = np.array(
        [[3 * j + list(adj[j]).index(i) for j in row] for i, row in enumerate(adj)]
    )
    return adj, idx


def launch_and_projection(posts, split):
    """Build the 20 by 20 projected operator by the readiness angle difference."""
    adj, _ = contacts()
    l = np.exp(-np.asarray(posts) / 64) / 16

    def angle(q):
        return np.arcsin(np.exp((3 + sqrt(5) - q) / 64))

    odd = l * np.sin((angle(14 - split) - angle(14 + split)) / 2)
    outgoing = l * np.sin(angle(14))
    v = np.column_stack(
        [outgoing / sqrt(3)] * 3 + [np.sqrt(1 - outgoing**2 - odd**2), odd]
    )
    matrix = np.diag(1 - outgoing**2 - 2 * odd**2)
    matrix[np.arange(20)[:, None], adj] = outgoing[:, None] * outgoing[adj] / 3
    return v, matrix


def response(sender, posts, split, n=1536):
    """Recover every terminal slot including the orthogonal outcomes at that home."""
    _, idx = contacts()
    v, d = launch_and_projection(posts, split)
    omega, basis = np.linalg.eigh(d)
    if max(abs(omega)) > 1 + 1e-12:
        raise ValueError("Invalid spectral input")
    angles = np.arccos(np.clip(omega, -1, 1))

    # Eigenvalues of D are near +1. Use sinc to include the zero angle.
    def weight(t):
        values = t * np.sinc(t * angles / np.pi) / np.sinc(angles / np.pi)
        return v * (basis @ (values * basis[sender]))[:, None]

    outgoing = weight(n)
    outgoing[:, :3] = outgoing[:, :3].ravel()[idx]
    outgoing[:, 4] *= -1
    answer = (outgoing - weight(n - 1)) ** 2
    if abs(answer.sum() - 1) > 2e-8:
        raise ValueError("Unnormalized prediction")
    return answer


@cache
def forecast(sender, posts, split):
    return response(sender, posts, split).sum(axis=1)


@cache
def dephased(sender, posts, split):
    """Destroy port coherence at every exchange but keep all local intensities."""
    _, idx = contacts()
    slots, _ = launch_and_projection(posts, split)
    transition = np.zeros((100, 100))
    for j, row in enumerate(slots):
        block = slice(5 * j, 5 * j + 5)
        transition[block, block] = (2 * np.outer(row, row) - np.eye(5)) ** 2
    perm = np.arange(100).reshape(20, 5)
    perm[:, :3] = (idx // 3) * 5 + idx % 3
    start = np.zeros_like(slots)
    start[sender] = slots[sender] ** 2
    result = np.linalg.matrix_power(transition[perm.ravel()], 1536) @ start.ravel()
    assert abs(result.sum() - 1) < 1e-9
    return result.reshape(20, 5).sum(axis=1)


def choices(sender, split, cash, incident, last):
    """Freeze all predictions before receiving a report for this flight."""
    common = tuple(x + y for x, y in zip(cash, incident, strict=True))
    estimates = {
        "live": forecast(sender, common, split),
        "reserve": forecast(sender, tuple(cash), split),
        "dephased": dephased(sender, common, split),
    }
    if last is None:
        # The two locations in the original preparation. Change only the writing.
        assert incident[0] + incident[12] == 1
        other = [0] * 20
        h = 12 if incident[0] else 0
        other[h] = other[h + 1] = 1
        estimates["other_edge"] = forecast(
            sender, tuple(x + y for x, y in zip(cash, other, strict=True)), split
        )
    else:
        previous, capture, paid, opposite = last

        def redirect(home):
            values = list(common)
            values[paid] -= 1
            values[home] += 1
            assert min(values) >= 0
            return forecast(sender, tuple(values), split)

        estimates["opposite"] = redirect(opposite)
        estimates["captured"] = redirect(capture)
        estimates["no_flight"] = redirect(previous)
        estimates["coin_blind"] = (estimates["live"] + estimates["opposite"]) / 2
    return estimates
