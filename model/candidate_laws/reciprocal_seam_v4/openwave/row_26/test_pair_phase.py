"""Known phase plates around the unchanged alternating comparisons."""

import json
import numpy as np
import pytest

from . import pair_ruler as ruler

SIGMA = (-1.0) ** np.arange(6)
G = 1 / np.sqrt(2)
MASK = (ruler.wall.WORDS == 1).astype(int)


def visit(state, layer, dose, correct):
    # Phase colour 2 before and after the registered turn. Add the
    # optional wait phase once at the two ends of layer A.
    bonds = ruler.LAYERS[layer]
    active = np.zeros(6, bool)
    for j in bonds:
        active[j : j + 2] = True
    plate = np.exp(0.5j * dose * ((SIGMA * active) @ MASK))
    z = ruler.wall.turn(plate[:, None, None] * state, bonds)
    if correct:
        z *= np.exp(1j * np.pi / 12 * ((~active) @ MASK))[:, None, None]
    return plate[:, None, None] * z


def reports(sender, origin, dose, correct):
    # The all-1 and five one-marker columns are the only possible
    # environment inputs for a detected word. Other attempts score zero.
    sites = np.flatnonzero(np.arange(6) != sender)
    empty = np.r_[0, ruler.IDS[sites]]
    z = np.zeros((729, 2, 6), complex)
    z[empty, :, np.arange(6)] = 1
    z[empty + ruler.IDS[sender], :, np.arange(6)] = ruler.wave.SIGNS
    frames = []
    for t in range(5):
        frames.append(z[np.r_[0, ruler.IDS]])
        if t < 4:
            z = visit(z, (origin + t) % 2, dose, correct)
    # Terminal scoring uses the same other-holder order as local_wave.
    columns = np.zeros((2, 5, 7, 243), complex)
    columns[:, :, :, np.r_[0, 3 ** np.arange(4, -1, -1)]] = np.array(frames).transpose(
        2, 0, 1, 3
    )
    perm = np.insert(sites, ruler.wave.SENDER, sender)
    arms = dict(ruler.six.launches())
    for name in ("dephased", "inner", "middle", "even_inner", "outer"):
        contrast = arms[name] - arms["dephased"]
        raw = ruler.wave.terminal(columns, contrast[np.ix_(perm, perm)])
        assert raw.min() > -1e-14 and raw.max() < 0.01
        yield ruler.wave.amplitude(raw, 1 / 243)


def measure(origin, dose, correct):
    x = np.stack([list(reports(i, origin, dose, correct)) for i in range(6)], axis=-1)
    assert abs(x - x[0]).max() < 1e-12
    z = x[0] * np.exp(-1j * np.pi * np.arange(5) / 4)[:, None, None]
    np.testing.assert_allclose(z[0], np.eye(6), atol=1e-12)
    return z


@pytest.mark.parametrize("correct", [False, True])
def test_one_start_and_both(correct):
    diagonals = []
    for sign in (1, -1):
        a, b = [measure(origin, sign * np.pi / 4, correct) for origin in (0, 1)]
        measured = np.diag(a[1]) * np.exp(1j * np.pi / 4)
        expected = (sign * SIGMA - 1j) * np.exp(1j * np.pi / 4) / 2
        expected[[0, -1]] = np.exp(1j * np.pi / 12) if correct else 1
        np.testing.assert_allclose(measured, expected, atol=1e-12, rtol=0)
        # From A alone. Compare independently to B and the next two counts.
        at_b = (a[2] + np.eye(6)) @ a[1].conj().T
        at_a = at_b.conj().T
        np.testing.assert_allclose(
            (b[2] + np.eye(6)) @ b[1].conj().T, at_a, atol=1e-12, rtol=0
        )
        for path, op in ((a, at_a), (b, at_b)):
            third = op @ path[2] - path[1]
            fourth = op.conj().T @ third - path[2]
            np.testing.assert_allclose(path[3:], [third, fourth], atol=1e-12, rtol=0)
        predicted = G * (np.eye(6, k=1) + np.eye(6, k=-1)).astype(complex)
        diagonal = (sign * SIGMA).astype(complex)
        diagonal[[0, -1]] /= 2
        diagonal[[0, -1]] += np.sqrt(3) / 2 if correct else G + 1j * (0.5 - G)
        predicted += np.diag(diagonal)
        np.testing.assert_allclose(at_a, predicted, atol=1e-12, rtol=0)
        # Holding the same, single-origin recurrence one step too far.
        error = abs(at_b @ a[2] - a[1] - a[3]).max()
        if correct:
            assert error < 1e-12
        else:
            assert error > 0.28
        diagonals.append(np.diag(at_a))
    np.testing.assert_allclose(
        diagonals[0] - diagonals[1], SIGMA * [1, 2, 2, 2, 2, 1], atol=1e-12, rtol=0
    )


def test_unmodified_and_error_budget():
    data = json.loads(ruler.OUT.read_bytes())
    recorded = (
        np.array(data["impulse_real"]) + 1j * np.array(data["impulse_imag"])
    ) / data["amplitude_denominator"]
    z = measure(0, 0, False)
    np.testing.assert_allclose(
        z * np.exp(1j * np.pi * np.arange(5) / 4)[:, None, None],
        recorded[:5],
        atol=1e-12,
        rtol=0,
    )
    err = 6 * 486 * np.sqrt(2) * 1e-6
    assert 3 * err + err**2 < 0.013
