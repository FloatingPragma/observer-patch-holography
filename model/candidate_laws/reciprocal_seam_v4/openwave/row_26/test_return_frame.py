"""Independent backwards effects, neutral turns and a fully resolved monitor."""

import json

import numpy as np
import pytest

from . import return_frame as a


@pytest.fixture(scope="module")
def key():
    return a.h.r.v.find(a.h.r.md.GROUP)[0]


@pytest.fixture(scope="module", params=[0, -1])
def panel(request, key):
    f = request.param
    data = json.loads(a.OUT.read_bytes())["fields"][str(f)]
    assert a.panel(key, f) == data
    return a.apparatus(key, f), data


def test_two_histories_force_equal_modes(panel):
    (u, lower, v, p), data = panel
    exchanged = lower[:, [0, 2, 3]].sum(axis=1) == 3
    steps = [v.T @ u @ v, (v.T @ u[:, exchanged]) @ (u[exchanged] @ v)]
    commutators = []
    k = np.linalg.inv(p)
    k /= k.trace()
    gain = 0.0
    for step, prob in zip(steps, data["history_probabilities"], strict=True):
        np.testing.assert_allclose(step.conj().T @ step, prob * np.eye(3), atol=1e-10)
        commutators.append(np.kron(step, np.eye(3)) - np.kron(np.eye(3), step.T))
        m = a.Q.T @ step @ a.Q
        gain += np.trace(p @ (m @ k @ m.conj().T - m.conj().T @ m @ k)).real
    assert np.linalg.matrix_rank(np.vstack(commutators), tol=1e-10) == 7
    assert abs(gain - data["local_action_increase_lower"]) < 1e-10
    assert gain > 0.0023


def test_finite_prefix_backwards(panel):
    (u, lower, v, p), data = panel
    # A terminal return with odd 02 is the single normalized slot difference.
    odd = (v[:, 0] - v[:, 1]) / np.sqrt(2)
    yes = np.outer(odd, odd)
    target = np.any(v != 0, axis=1)
    normalized = np.linalg.inv(p)
    normalized /= np.trace(normalized)
    for monitor, row in data["monitors"].items():
        if monitor == "binary":
            failures = [np.flatnonzero(~target)]
        else:
            words = lower[:, a.TEAMS[monitor]]
            failures = [
                np.flatnonzero(np.all(words == x, axis=1))
                for x in np.unique(words[~target], axis=0)
            ]
        hit = np.zeros_like(u)
        for freq in row["cumulative_odd"]:
            prev = yes.astype(complex)
            for subset in failures:
                ids = np.ix_(subset, subset)
                prev[ids] += hit[ids]
            hit = u.conj().T @ prev @ u
            effect = v.T @ hit @ v
            assert abs(np.trace(effect @ a.Q @ normalized @ a.Q.T) - freq) < 1e-10
            assert np.max(abs(effect @ a.S)) < 1e-12
        assert row["excess_at_eight"] > 0.003
        assert row["equal_modes_at_eight"] < 0.25
        if monitor == "local":
            assert row["excess_at_eight"] > 0.015
        if monitor == "binary":
            assert row["cumulative_odd"][2] - data["launch_odd"] > 0.039
        # Coherences with the uniform alternative cannot rescue this candidate.
        for m in (0.45, 2 / 3):
            x = a.Q @ normalized @ a.Q.T * m + (1 - m) * np.outer(a.S, a.S)
            mix = np.outer(a.Q[:, 0], a.S) * 0.05j
            x = x + mix + mix.conj().T
            assert np.linalg.eigvalsh(x)[0] > 0
            excess = np.trace((effect - v.T @ yes @ v) @ x).real
            assert abs(excess - m * row["excess_at_eight"]) < 1e-10


def test_resolving_every_lower_pattern(panel):
    (u, lower, _, _), _data = panel
    patches = [
        np.flatnonzero(np.all(lower == x, axis=1)) for x in np.unique(lower, axis=0)
    ]
    transition = np.zeros((20, 20))
    for i, rows in enumerate(patches):
        for j, cols in enumerate(patches):
            block = u[np.ix_(rows, cols)]
            prob = np.linalg.norm(block) ** 2 / 3
            transition[i, j] = prob
            assert np.max(abs(block.conj().T @ block - prob * np.eye(3))) < 1e-12
            assert abs(abs(a.S @ block @ a.S) ** 2 - prob) < 1e-12
    assert np.count_nonzero(transition > 1e-12) == 212
    assert np.min(np.linalg.matrix_power(transition, 6)) > 0.018


def test_passive_match_rates(panel):
    (u, lower, v, _), data = panel
    slots = a.TEAMS["local"]
    indices = (lower[:, slots] == 0).all(axis=1)
    phase, w = np.linalg.eig(u)
    assert len(np.unique(phase)) == 60

    def hit(x, age):
        if age == "delayed":
            return (abs(w[indices]) ** 2).sum(axis=0) @ (abs(w.conj().T @ v @ x) ** 2)
        y = v @ x
        for _ in range(int(age)):
            y = u @ y
        return np.linalg.norm(y[indices]) ** 2

    rows = data["terminal_match"]
    for age, entry in rows.items():
        rate = hit(a.S, age)
        assert abs(rate - entry["uniform"]) < 1e-9
        x, y = a.Q.T
        z = (hit(x, age) + hit(y, age)) / 2
        off = hit((x + y) / np.sqrt(2), age) - z
        imag = z - hit((x + 1j * y) / np.sqrt(2), age)
        limits = np.linalg.eigvalsh(
            [[hit(x, age), off + 1j * imag], [off - 1j * imag, hit(y, age)]]
        )
        assert np.max(abs(limits - entry["other_extrema"])) < 1e-9
        assert np.max(abs(limits / rate - entry["odds_factors"])) < 1e-9
    assert np.max(abs(np.asarray(rows["1"]["odds_factors"]) - 1)) < 1e-10
    assert min(rows["2"]["odds_factors"]) > 1.69
    assert max(rows["3"]["odds_factors"]) < 0.757
    assert max(rows["delayed"]["odds_factors"]) < 0.534
