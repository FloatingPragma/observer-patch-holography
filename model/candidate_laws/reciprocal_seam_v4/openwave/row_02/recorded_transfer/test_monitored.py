"""Cross-check selected histories against isolated links and the first-return monitor."""

from fractions import Fraction

import numpy as np
import pytest

from . import monitored as m
from ....dynamics import RATE


def test_reversal_witness():
    words = list(m.histories(9))
    assert len(set(words)) == len(words) == 142
    assert len({tuple(a*4**(9-len(w)) for a in m.axis(w)) for w in words}) == 45

    def dot(word):
        x, y, z = m.axis(word)
        a, b, c = m.axis(m.LAST)
        return Fraction(3*(a*x+b*y)+c*z, 4**(len(word)+len(m.LAST)))

    assert dot(m.LAST) == 1
    assert max(map(dot, words)) == Fraction(841, 1024)


@pytest.mark.parametrize("field", [0, -1])
def test_three_flag_history(field):
    s, _, _, basis = m.d.apparatus(field)
    # Independent two-level transfer factors for each mixed-charge contact.
    i = basis[:, 0].argmax()
    detuning = s.electric[s.swaps[list(s.layers[1]), i]]-s.electric[i]
    freq = np.hypot(RATE, detuning/2)
    cross = (RATE*np.sin(freq)/freq)**2
    stay = np.prod(1-cross)
    back = np.prod(cross)**2
    assert stay > .125 and back > .0155
    words = [*m.histories(9), m.LAST]
    match, odd = m.events(field, words)
    key, _ = m.d.ranges.v.find(m.d.GROUP)
    earlier = list(m.local.monitor(key, field))[1][0]
    for j in (0, 1):
        np.testing.assert_allclose(odd[j], earlier[words[j]], atol=1e-14)
    r = m.d.ranges
    for word, p, a in zip(words, match, odd, strict=True):
        n = word.count("7")
        weight = back**n*stay**(len(word)-2*n)
        np.testing.assert_allclose(p/weight, np.eye(3), atol=1e-12, rtol=0)
        coords = r.coordinates(r.Q.T @ a @ r.Q/weight)
        target = np.sqrt([3, 3, 1])*m.axis(word)/4**len(word)
        np.testing.assert_allclose(coords, np.r_[1, target], atol=1e-12, rtol=0)
        assert np.linalg.norm(a @ r.S) < weight*1e-12


def test_sampling_includes_all_unmatched_trials():
    summary, raw = m.replay()
    for row, t in zip(summary, raw, strict=True):
        assert row["words"] == 143 and row["minimum_matches"] > 245000
        assert row["short_lower"] > .01 and row["longer_upper"] < -.002
        bad = t["records"].copy()
        bad[0, 0] = [m.d.DRAWS, 0, 0]
        with pytest.raises(ValueError, match="Unresolved"):
            m.compare(bad)
        bad[0, 0, 0] -= 1
        with pytest.raises(ValueError, match="Missing"):
            m.compare(bad)
