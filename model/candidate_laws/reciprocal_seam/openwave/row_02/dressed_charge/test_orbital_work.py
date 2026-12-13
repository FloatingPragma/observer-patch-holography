"""Full-column check of the cycle, separate from the integer polynomial."""

from fractions import Fraction
from itertools import permutations

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import orbital_work as ow


def direct(gain, time):
    # Share the cell edge list and selected space. Construct K from the action
    # on words, use all twelve axes and retain the whole post-cycle output.
    words = list(permutations(range(12), 2))
    edges = ow.ob.marker.frame_turns.CELL_SEAMS
    h = np.zeros((132, 132))
    for k, (left, right) in enumerate(words):
        for i, j in edges:
            swap = {i: j, j: i}
            target = words.index((swap.get(left, left), swap.get(right, right)))
            h[k, k] += gain/2
            h[target, k] -= gain/2
    unitary = expm(-1j*time*h)
    c = ow.basis()[0].astype(float)
    total = np.zeros((8, 8), dtype=complex)
    for vertex in range(12):
        side = {vertex}
        for pair in edges:
            if vertex in pair:
                side.update(pair)
        assert len(side) == 6
        phase = np.exp(1j*np.pi/3*np.array([i in side for i, _ in words]))[:, None]
        out = phase.conj()*(unitary @ (phase*c))
        total += (out.conj().T @ h @ out-c.T @ h @ c)/12
    return total


@pytest.mark.parametrize("multiplier", [2, 4])
def test_full_exponential(multiplier):
    m = ow.matrix(multiplier)
    gram = 600*(np.eye(4)+1)
    np.testing.assert_allclose(direct(multiplier/4, 8/3), np.kron(m, gram), atol=1e-10,
                               rtol=0)
    re, im, denominator, error = ow.form(multiplier)
    assert ow.negative(re, im, denominator, error) == (multiplier == 4)
    if multiplier == 4:
        assert not ow.negative(re, im, denominator, Fraction(19, 1000))
    with pytest.raises(ValueError, match="gain"):
        ow.form(1)


def test_dwell_changes_the_result():
    assert np.max(abs(direct(1, 0))) < 1e-10
    for wait in (7/3, 3):
        work = direct(1, wait)[::4, ::4]/1200
        assert np.linalg.eigvalsh(work)[1] > .01


def test_source_and_odd_counts():
    for result in ow.run()["simulated"]:
        gain = result["gain"]
        model = ow.matrix(int(4*gain))
        readings, raw = [], []
        for bank in result["counts"]:
            assert sum(bank[x] for x in ("herald_miss", "selector_miss", "filter_miss",
                                         "odd", "even")) == ow.ATTEMPTS
            readings.append(bank["odd"]/(bank["odd"]+bank["even"]))
            raw.append(bank["odd_probability"])
        for rates, error in [(readings, result["error"]), (raw, 1e-12)]:
            work = 30*gain*np.diff(np.array(rates).reshape(4, 2), axis=1).ravel()
            recovered = ow.reconstruct(work)
            assert np.linalg.norm(recovered-model, 2) <= error
        assert result["error"] < .00564*gain
        lower, upper = result["stationary_work"]
        assert (lower < -.0575 if gain == 1 else lower > .1665)
        assert upper < -.1073
