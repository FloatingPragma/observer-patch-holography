"""Check the occupation decoder against energy measurements on the complete graph."""

import numpy as np
from math import sqrt

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import weak_switch as s


def test_spectrum_and_lower_bound():
    words = s.c.w.WORDS
    basis = s.c.t.delivery.f.star.basis()
    m = np.zeros((4, 4))
    for word, v in zip(words, basis, strict=True):
        m += len({0, 8}.intersection(word))*np.outer(v, v)
    low = .5-21*sqrt(10)/275
    np.testing.assert_allclose(np.linalg.eigvalsh(m), [low, .5, .5, 1-low],
                               rtol=0, atol=1e-14)
    d = s.floor()
    assert abs(d["occupation"]-low) < 1e-15
    assert .21259 < d["mean"] < .21260
    assert .43467 < d["spread"] < .43468


def test_work_against_full_release_and_common_offset():
    # Project onto the two even sectors plus the complementary sector by
    # retaining every physical word, with no restriction on the exit.
    b = s.c.book(False)
    energy = 5-sqrt(10)/2
    for row in s.run()["measurements"]:
        assert sum(row["counts"])+row["failure"] == 2**73
        v = b.vector(0, row["word"])
        assert abs(v@v-1) < 1e-13
        after = b.kinetic@v+b.energy*v
        for offset in (0., 11.):
            amount = after+offset*v-(energy+offset)*v
            mean = v@amount
            var = amount@amount-mean**2
            assert row["mean"][0] < mean < row["mean"][1]
            assert row["variance"][0] < var < row["variance"][1]
            assert row["spread"][0] < sqrt(var) < row["spread"][1]
        # Measuring only the instantaneous boundary operator agrees on
        # the first two moments. The third is a separate prediction.
        actual = amount@(b.kinetic@amount+(b.energy-energy)*amount)
        k = np.arange(4)
        boundary = s.visits(row["word"])@(k*k*(k+3)/8)
        assert abs(actual-boundary) > .01
