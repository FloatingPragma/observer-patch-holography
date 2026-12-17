import numpy as np
import pytest

from . import dial_space as b


def test_blind_slot_permutations_and_direct_edge():
    f = np.array(b.load("dial_field")["prompt_numerators"])
    rng = np.random.default_rng(1235)
    order = np.concatenate([3 * i + rng.permutation(3) for i in range(10)])
    taps = np.sign(f[np.ix_(order, order)])
    z, edges = b.align(taps, omit=(7, 9))
    direct, full = b.align(taps, origin=5)
    assert set(full) - set(edges) == {"YZ"}
    assert len(full) == 10
    C, U = b.distances(z)
    assert C[7, 9] == U[7, 9] == 1
    assert np.array_equal(b.distances(direct), (C, U))
    np.testing.assert_array_equal((C, U), b.distances(b.align(f)[0]))
    broken = f.copy()
    broken[21:24, 27:30] = f[[22, 21, 23], 27:30]
    broken[27:30, 21:24] = broken[21:24, 27:30].T
    with pytest.raises(ValueError, match="loop|mismatch"):
        b.align(broken)
    broken[21:24, 27:30] = 0
    with pytest.raises(ValueError, match="reciprocal"):
        b.align(broken)


def test_held_angular_survey_and_contrast():
    record = b.end_to_end()
    saved = b.load("dial_space")
    assert record["min_nonzero_absolute_tap"] == pytest.approx(1 / 9)
    for p, prev in zip(record["panels"], saved["panels"], strict=True):
        assert p["excluded_pairs_direct_source"] == ["1Z", "2Z", "YZ", "WZ"]
        assert p["directions"] == prev["directions"]
        assert p["height_squared"][0] > 0.034
        assert p["hull_cubic_material"] == pytest.approx(0.862085036695627)
    assert record["matched"]["star_rank"] == 1
    assert abs(record["matched"]["shift_squared"]) < 1e-12
    assert record["direct_source"]["star_rank"] == 2
    assert record["direct_source"]["shift_squared"] > 0.044
    assert record["direct_source_YZ_via_tree"] > 2.1
