"""Independently verify the six-state sectors and the recoil inverse."""
from copy import deepcopy

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import neutral_exchange as m


def transform(sign):
    result = np.zeros((12, 6))
    for j, word in enumerate(m.WORDS):
        result[j, m.GROUP[j]] = 1 if word.index(4) < word.index(0) else sign
    return result/np.sqrt(2)


@pytest.mark.parametrize("gain", (1., .5))
def test_no_interchange_phase_in_the_compiler(gain):
    h, swaps = m.generator(gain)
    even, odd = transform(1), transform(-1)
    np.testing.assert_array_equal(h, h.T)
    for s in swaps:
        assert set(s.flatten()) == {0., 1.}
        np.testing.assert_array_equal(s@s, np.eye(12))
    np.testing.assert_allclose(h@even, even@m.bare.junction(gain), atol=1e-14)
    # The odd register carries one extra price when B holds a neutral.
    wedge = m.bare.junction(gain, odd=True)+np.diag([0, 1, 0, 1, 0, 1])
    v = odd@np.diag([1, 1, 1, -1, -1, -1])
    np.testing.assert_allclose(h@v, v@wedge, atol=1e-14)
    for t in (1/3, 1., 4., 7.):
        assert abs((odd.T@expm(-1j*t*h)@odd)[3, 0]) < 1e-13


def test_independent_filter_and_work_readout():
    for result in m.run()["readings"]:
        g, x = result["gain"], result["frequency"]
        h, _ = m.generator(g)
        v = np.linalg.matrix_power((np.eye(12)+expm(1j*(x*np.eye(12)-h)))/2,
                                   m.STEPS)[:, m.START]
        assert abs(np.linalg.norm(v)**2-result["keep"]) < 1e-11
        v /= np.linalg.norm(v)
        address = np.array([-.5, 0., .5, 1., .5, 0.])[m.GROUP]
        # Independent double commutator on the entire joint space.
        delta = address[:, None]-address[None, :]
        mass = -1/np.vdot(v, (delta**2*h)@v).real
        assert result["inertia"][0] < mass < result["inertia"][1]
        w = np.exp(1j*address)*v
        work = np.vdot(w, h@w).real-np.vdot(v, h@v).real
        speed = np.vdot(w, (-1j*delta*h)@w).real
        assert abs(work-result["work"]) <= 3*m.EPS
        assert abs(speed-result["speed"]) <= 3*g*m.EPS/4
        # The lower line in either contact setting belongs to the symmetric sector.
        assert (abs(x-.25) < .06) == (abs(result["energy"]-np.linalg.eigvalsh(h)[0]) < 1e-10)


def test_tour_and_neutral_record_change_while_charge_is_fixed():
    for i, row in enumerate(m.run()["readings"]):
        expected = m.bare.coincidence(row["gain"], 0, False, 12)
        assert abs(row["minus"][0]-i % 2) <= m.EPS/2
        assert abs(row["minus"][1]-.5) <= m.EPS/2
        assert abs(row["cd"][0]-expected*(1-i % 2)) <= m.EPS/2
        assert abs(row["cd"][1]-expected/2) <= m.EPS/2
        if i % 2:
            assert row["cd"][2] < m.EPS/2


def test_remote_decoder_uses_all_six_pairs_and_the_check_link():
    data = m.run()
    table = np.array(data["listeners"])
    reading = data["readings"][1]
    raw = deepcopy(reading["counts"])
    for row in raw["arms"]:
        row["after"] = [s[::-1] for s in row["after"]]
    raw["arrivals"] = [s[::-1] for s in raw["arrivals"]]
    r = m.decode(raw, 1., table[::-1])
    assert abs(r["speed"]-reading["speed"]) < 1e-12
    assert r["cd"] == reading["cd"]
    with pytest.raises(ValueError):
        m.decode(raw, 1., -table)
    bad = table[::-1].copy()
    bad[:, -1] *= -1
    with pytest.raises(ValueError, match="listener"):
        m.decode(raw, 1., bad)
    raw["arrivals"][0][0] += 1
    with pytest.raises(ValueError, match="invalid"):
        m.decode(raw, 1., table[::-1])


def test_no_alternating_single_lower_complement():
    # A single U among three neutral sites carries the permutation representation.
    projectors = []
    for order in ((1, 0, 2), (0, 2, 1)):
        p = np.eye(3)[list(order)]
        projectors.append(np.eye(3)+p)
    assert np.linalg.matrix_rank(np.vstack(projectors)) == 3
