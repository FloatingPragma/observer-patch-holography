import numpy as np
import pytest

from . import gateway_strength as instruments
from . import law


@pytest.mark.parametrize('bad', [-0.01, 1.01, True, np.nan, np.inf, 0.3j])
def test_rejects_an_invalid_pointer_strength(bad):
    with pytest.raises(ValueError):
        instruments.port_operations(law.B, bad)


def test_unsharp_instrument_is_more_than_noise_in_the_classical_record():
    for kind in law.FRAMED:
        sharp = instruments.port_operations(kind, 1)
        weak = instruments.port_operations(kind, 0.5)
        d = weak.shape[1]
        assert np.linalg.matrix_rank(weak[0]) == d
        assert np.linalg.matrix_rank(sharp[0], tol=1e-12) == 1
        actual = sum(abs(np.trace(k)) ** 2 for k in weak) / d**2
        assert actual == pytest.approx(instruments.optimal_fidelity(d, 0.5))
        # A classical mistake on the pointer leaves the unread native channel
        # invariant.
        confused = np.eye(12) / 2 + np.ones((12, 12)) / 24
        noisy = np.sqrt(confused)[:, :, None, None] * sharp
        native_fidelity = np.sum(abs(np.trace(noisy, axis1=-2, axis2=-1)) ** 2) / d**2
        assert native_fidelity == pytest.approx(1 / d)
        assert native_fidelity < actual


def test_split_pair_threshold_and_sharp_endpoint():
    rows = instruments.split_pair_survival()
    assert rows['boundary-0.001']['sharp_coincidence'] < 1 / 18 < rows['boundary+0.001']['sharp_coincidence']
    assert rows['boundary']['sharp_coincidence'] == pytest.approx(1 / 18)
    assert rows['boundary']['minimum_partial_transpose_eigenvalue'] == 0
    assert rows['1']['positive_first_pairs'] == 132
    assert rows['1']['sharp_coincidence'] == pytest.approx(2 / 27)
