"""Cross-check the sixteen-seat cut, dark line and one-record charge transfer."""

from fractions import Fraction

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import expm_multiply, splu

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    medium_open as reader, medium_source as source,
)


def test_native_launches_and_exit_bound():
    codes, flux, flip, parity, h0, center = reader.chain(1)
    assert len(codes) == 12870
    order = source.A[:8][::-1] + source.B[:8]
    for word in source.WORDS[8]:
        left = tuple(map(int, word))
        for launch in source.launches(left, tuple(1-x for x in left)):
            code = sum((launch.labels[a] == source.L) << i for i, a in enumerate(order))
            i = np.searchsorted(codes, code)
            assert parity[i] == i and flip[i] and 3*flux[i] == launch.flux[10, 11]
            unlike = sum(launch.labels[a] != launch.labels[b] for a, b in zip(order, order[1:]))
            np.testing.assert_allclose(36*(h0[i, i]+center[i, i]-.5*unlike)+48,
                                       launch.costs[-1], atol=1e-10)
            v = np.zeros(len(codes))
            v[i] = 1
            out = expm_multiply((-1j/3)*(h0+center), v)
            assert np.sum(abs(out[flux != flux[i]])**2) >= reader.exit_bound(1, flux[i], 1)
    np.testing.assert_allclose(reader.exit_bound(1, -1, 1), float(Fraction(121, 20736)))
    np.testing.assert_allclose(reader.exit_bound(.5, 1, 1), 1/324)


def test_bright_threshold_and_dark_crossing():
    for gain, first, parity, gaps, strength in (
        (1, 2, [-1, 1], [.369278857, .370681038], .409466986),
        (.5, 1, [1, -1], [.261766364, .265163439], .275959348),
    ):
        panel = reader.panel(gain)
        lines = panel["lines"]
        assert [x["parity"] for x in lines[1:3]] == parity
        np.testing.assert_allclose([x["gap"] for x in lines[1:3]], gaps, atol=1e-9, rtol=0)
        np.testing.assert_allclose(lines[first]["flux_strength"], strength, atol=1e-9)
        assert lines[3-first]["flux_strength"] < 1e-18
        assert max(lines[3-first]["closed_overlaps"]) < 1e-18
        for line in lines:
            assert abs(sum(line["cut_weights"])+line["remaining"]-1) < 1e-10
        assert all(0 < x["exit_lower"] < x["exit_probability"] for x in panel["closed"])
    assert reader.panel(1, .90)["lines"][1]["parity"] == 1
    assert reader.panel(1, .95)["lines"][1]["parity"] == -1


def test_independent_parity_inertia():
    # Count the lowest three lines without using the eigensolver or its trial vectors.
    for gain, edge in ((1, 1.399), (.5, 1.158)):
        _, _, _, reflection, h0, center = reader.chain(gain)
        ids = np.arange(len(reflection))
        shifted = h0 + center - edge*sparse.eye(len(ids))
        for sign, expected in ((-1, 1), (1, 2)):
            keep = ids[ids < reflection] if sign < 0 else ids[ids <= reflection]
            i = np.arange(len(keep))
            u = sparse.csr_matrix((np.r_[np.ones(len(i)), np.full(len(i), sign)],
                                   (np.r_[keep, reflection[keep]], np.r_[i, i])),
                                  shape=(len(ids), len(i)))
            factor = splu((u.T @ shifted @ u).tocsc(), permc_spec="MMD_AT_PLUS_A",
                          diag_pivot_thresh=0, options={"SymmetricMode": True, "Equil": False})
            np.testing.assert_array_equal(factor.perm_c, factor.perm_r)
            pivots = factor.U.diagonal()
            assert min(abs(pivots)) > 1e-8 and np.count_nonzero(pivots < 0) == expected
