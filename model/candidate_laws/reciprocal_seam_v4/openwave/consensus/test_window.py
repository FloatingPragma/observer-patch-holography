"""Independent terminal sign check on the two three-holder arms."""

import numpy as np
import pytest
from scipy.linalg import expm


def contrast(x, y):
    weight = abs(x) ** 2 + abs(y) ** 2
    odd = abs(x - y) ** 2 / 2
    phase = abs(1j * x - y) ** 2 / 2
    return np.hypot(odd - weight / 2, phase - weight / 2)


def contacts(h, whole):
    identity = np.eye(3)
    field = h * np.diag([0, 1, 2])
    phase = expm(-0.5j * field)
    for i in (1, 0):
        difference = identity[i] - identity[i + 1]
        exchange = np.outer(difference, difference)
        if whole:
            yield phase @ (identity - exchange) @ phase
        else:
            yield expm(-1j * (field + np.pi / 4 * exchange))


@pytest.mark.parametrize("h", [0, 1 / 108])
@pytest.mark.parametrize("whole", [False, True])
def test_all_sharp_launches(h, whole):
    first, second = contacts(h, whole)
    transfer = abs(first[1, 2]) ** 2
    assert abs(transfer - abs(second[0, 1]) ** 2) < 1e-14
    assert transfer > 0.49
    columns = np.eye(3)
    scores = []
    for n in range(1028):
        i = 1 - n % 2
        pair = slice(i, i + 2)
        after = (first if n % 2 == 0 else second) @ columns
        scores.append(np.maximum(contrast(*columns[pair]), contrast(*after[pair])))
        columns = after
    windows = np.maximum(scores[:-1], scores[1:])
    if whole:
        assert np.max(windows) == 0
    else:
        bound = np.sqrt(min(transfer, 1 - transfer)) / 4
        assert np.min(windows) >= bound > 0.17677603
        expected = (
            [0.23313406, 0.24516972, 0.23240214]
            if h
            else [0.23617394, 0.24993680, 0.23617394]
        )
        np.testing.assert_allclose(windows.min(axis=0), expected, rtol=0, atol=6e-9)


@pytest.mark.parametrize("transfer", [0, 0.125, 0.5, 0.875, 1])
def test_pair_bound_and_equality(transfer):
    # Real rotation. The bisector of the nearer signed population axes
    # saturates the bound, including the deterministic limits.
    angle = np.arcsin(np.sqrt(transfer))
    start = -angle / 2 if transfer <= 0.5 else (np.pi / 2 - angle) / 2
    for weight in (0, 0.5, 1):

        def measured(a):
            x, y = np.sqrt(weight) * np.array([np.cos(a), np.sin(a)])
            assert abs(contrast(x, 1j * y) - abs(x * y)) < 1e-14
            return contrast(x, y)

        peak = max(measured(start), measured(start + angle))
        assert abs(peak - weight * np.sqrt(min(transfer, 1 - transfer)) / 2) < 1e-14
