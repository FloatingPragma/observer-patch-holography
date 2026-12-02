import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_03.clock_draws import _binomial, multinomial


def test_archived_mode_at_one_third():
    rng = np.random.Generator(np.random.PCG64(np.random.SeedSequence([2026120303, 1])))
    # First X/X panel, then the first count of the Y/X panel, on the same stream.
    first = multinomial(rng, 1024, [0, 0, .5, 0, 0, 0, .5, 0, 0])
    assert first.tolist() == [0, 0, 530, 0, 0, 0, 494, 0, 0]
    assert rng.binomial(1024, .25) == 254
    assert _binomial(rng, 770, 1/3) == 250


def test_zero_shots_and_deterministic_clock():
    rng = np.random.default_rng(42)
    for k in range(9):
        p = np.eye(9)[k]
        assert multinomial(rng, 0, p).tolist() == [0]*9
        assert np.array_equal(multinomial(rng, 1024, p), 1024*p)


@pytest.mark.parametrize("p", [[], [0]*9, [1]*9, [float("nan")]+[0]*8,
                              [-1, 2]+[0]*7, [1/3, 2/3]+[0]*7])
def test_invalid_clock_laws(p):
    with pytest.raises(ValueError):
        multinomial(np.random.default_rng(42), 1024, p)
