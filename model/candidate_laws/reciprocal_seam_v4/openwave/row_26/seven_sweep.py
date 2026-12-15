"""Two local comparison settings for a one-mark tree. The first covers a sweep."""

from itertools import combinations
import json
from pathlib import Path
import numpy as np

from . import seven_flow as s

OUT = Path(__file__).with_suffix(".json")
SECOND = s.UNITS + 4 * np.arange(7) / 7


def table(hist):
    """Real part of the mark coherences in the chosen detector chart."""
    assert hist.shape == (128,)
    mu = hist @ s.SIGNS
    n = sum(hist) / 2 - mu
    pair = s.SIGNS.T @ (hist[:, None] * s.SIGNS)
    x = (2 * pair + sum(hist) / 2 - mu[:, None] - mu[None, :]) / 3
    np.fill_diagonal(x, n)
    return x


def all_pairs(first, second):
    """Return rho_ij, the conjugate of the oriented product psi_i^* psi_j."""
    x = table(first)
    y = table(second)
    m = x.astype(complex)
    for i, j in combinations(range(7), 2):
        delta = np.pi * (j - i) / 7
        imag = (y[i, j] - np.cos(delta) * x[i, j]) / np.sin(delta)
        m[i, j] -= 1j * imag
        m[j, i] = m[i, j].conjugate()
    d = np.exp(1j * s.UNITS * np.pi / 4)
    return d[:, None] * m * d.conj()[None, :]


def rotations(layers, units, start=5):
    """Longest real propagation prefix from the stated angles on this guide."""
    R = np.eye(7)
    phase = units.copy()
    for step in range(5):
        for e in layers[(start + step) % len(layers)]:
            i, j = map(s.NAMES.index, e)
            diff = (phase[j] - phase[i]) % 8
            if diff not in (2, 6):
                return
            sign = 1 if diff == 2 else -1
            R[[i, j]] = (
                R[[i, j]] + np.array([-sign, sign])[:, None] * R[[j, i]]
            ) / np.sqrt(2)
            phase[[i, j]] -= 1
        yield R.copy(), phase.copy()


def sign_probabilities(rho, detector):
    return np.einsum("ki,ij,kj->k", detector, rho, detector.conj()).real


def examples(layers):
    yield from s.targets(layers)
    for sign in (1, -1):
        rho = np.eye(7) / 7
        rho[1, 5] = rho[5, 1] = -sign / 7
        yield ("tenth_plus" if sign == 1 else "tenth_minus"), rho
        last = np.eye(7)[:, 1] - 1j * sign * np.eye(7)[:, 5]
        arm = s.propagator(layers, 5, 9).conj().T @ last
        yield ("arrival_B" if sign == 1 else "arrival_F"), np.outer(arm, arm.conj()) / 2


def report():
    data, layers, _ = s.registration()
    turns = list(rotations(layers, s.UNITS))
    assert len(turns) == 4
    eyes = [s.detector(), s.detector(angles=SECOND)]
    cases = {}
    ages = (5, 6, 7, 8, 9, 10, 16, 31, 64, 127)
    for name, rho in examples(layers):
        word = [sign_probabilities(rho, D) for D in eyes]
        M = table(word[0])
        rebuilt = all_pairs(*word)
        np.testing.assert_allclose(rho, rebuilt, rtol=0, atol=5e-14)
        positions = []
        for k in ages:
            U = s.propagator(layers, 5, k)
            observed = (U @ rho @ U.conj().T).diagonal().real
            answer = (U @ rebuilt @ U.conj().T).diagonal().real
            np.testing.assert_allclose(observed, answer, rtol=0, atol=1e-13)
            if 5 < k <= 9:
                R = turns[k - 6][0]
                np.testing.assert_allclose(
                    (R @ M @ R.T).diagonal(), answer, rtol=0, atol=1e-13
                )
            positions.append(observed)
        cases[name] = dict(
            first=s.pack(word[0]),
            second=s.pack(word[1]),
            sightings=s.pack(np.stack(positions)),
        )
    return dict(
        manifest_sha256=data["manifest_sha256"],
        order=s.NAMES,
        scale=s.SCALE,
        first_pi_over_four=s.UNITS.tolist(),
        second_pi_over_28=np.rint(7 * SECOND).astype(int).tolist(),
        visits=ages,
        cases=cases,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2) + "\n")
