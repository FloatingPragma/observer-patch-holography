"""Replay with full signed amplitudes and check the product ceiling on all cuts."""

from itertools import combinations, permutations
import json
from math import sqrt

import numpy as np

from . import packed_meeting as trial
from . import packed_phase as native


def test_record_and_native_columns():
    data = json.loads(trial.OUT.read_bytes())
    assert data == trial.receipt()
    layers = native.schedule()
    letters = native.proof.inputs()["words"]
    for side in ("N", "P"):
        raw, signs, initial = native.prepare(side)
        words, _, _, field = raw
        det = initial[:, :, 0].sum(0)
        turns = [(np.eye(5) + 1j * s) / (1 + 1j) for s in signs]
        table, _ = trial.decoder(letters[side], sum(layers, []))
        phase = np.exp(-1j * (field[:, :-1] ** 2).sum(1) / 108)
        state = initial[:, :, :4].copy()
        odd_rate = np.zeros((4, 4), complex)
        for layer in layers:
            for k in layer:
                if 3 <= k <= 6:
                    pair = (words[:, k] == 1) & (words[:, k + 1] == 1)
                    left = (words[:, :k] == 1).sum(1)
                    pre = state[pair & (left == 2)]
                    odd = ((pre - signs[2] @ pre) / 2).reshape(-1, 4)
                    odd_rate += odd.conj().T @ odd
            state *= phase[:, None, None]
            for k in layer:
                native.motion.gate(k, raw, turns)(state)
        mass = (abs(state) ** 2).sum(1)
        np.testing.assert_allclose(mass.sum(0), 1, atol=2e-12, rtol=0)
        hit = np.zeros(4)
        for row in np.flatnonzero(mass.sum(1)):
            j, paths = table[tuple(words[row] != 0)]
            assert np.count_nonzero(mass[row]) == 1
            history = paths[tuple(words[row] == 1)]
            y = det
            for k in history:
                y = turns[k] @ y
            value = state[row, :, j]
            assert np.linalg.norm(value - y * np.vdot(y, value)) < 1e-12
            if 2 in history:
                hit[j] += mass[row, j]
        np.testing.assert_allclose(
            hit, np.array(data["crossing"][side]) / data["scale"], atol=2e-12, rtol=0
        )
        np.testing.assert_allclose(odd_rate, np.diag(hit) / 3, atol=2e-12, rtol=0)


def test_all_schmidt_weights_and_late_bound():
    tensor = np.zeros((3, 3, 3))
    tensor[0, 1, 2] = tensor[1, 2, 0] = tensor[2, 0, 1] = 1
    tensor = tensor - tensor.swapaxes(0, 1)
    initial = np.tensordot(tensor, tensor, axes=0) / 6
    spec = trial.prior.inputs()
    table, _ = trial.decoder(spec["words"]["P"], sum(spec["guide"]["layers"], []))
    histories = {t for _, paths in table.values() for t in paths.values() if 2 in t}
    assert len(histories) == 27
    for history in histories:
        x = initial
        control = initial
        for k in history:
            x = (x + 1j * x.swapaxes(k, k + 1)) / (1 + 1j)
            if k != 2:
                control = (control + 1j * control.swapaxes(k, k + 1)) / (1 + 1j)
        assert abs(abs(np.vdot(initial, control)) - 1) < 1e-13
        assert abs(abs(np.vdot(x, control)) ** 2 - 5 / 9) < 1e-13
        weights = []
        for length in range(1, 4):
            for group in combinations(range(6), length):
                idx = list(group) + [i for i in range(6) if i not in group]
                matrix = x.transpose(idx).reshape(3**length, -1)
                weights.append(np.linalg.svd(matrix, compute_uv=False)[0] ** 2)
        assert abs(max(weights) - 5 / 9) < 1e-13
        assert abs(abs(np.vdot(x, initial)) ** 2 - 5 / 9) < 1e-13
    words = sorted(set(permutations((0, 0, 1, 1, 2, 2))))
    d, _ = trial.determinants()
    gram = d @ d.T
    repeats = np.array([len(set(w[:3])) < 3 for w in words])
    np.testing.assert_array_equal(
        48 * (d[:, repeats] @ d[:, repeats].T),
        36 * gram - np.outer(gram[:, 0], gram[0]),
    )
    denom = sum((6**i - 1) // 5 for i in range(1, 8))
    assert (3 - sqrt(5)) / (8 * denom) > 1.42e-6
