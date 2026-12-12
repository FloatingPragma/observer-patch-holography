"""Audit both directions, the central selector and the independent end switches."""

from itertools import product

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import (
    medium as m, medium_bounds as mb, medium_source as source, terminals,
)


@pytest.mark.parametrize("size", (8, 12))
@pytest.mark.parametrize("gain", (1., .5))
def test_charge_spectra_and_parked_reference(size, gain):
    result = m.two_directions(size, gain)
    lo, hi = result["interval"]
    assert 0 < lo < result["centered"] < hi
    assert hi-lo < 7e-6
    base = mb.bounds(size, 0, gain)
    for sign, row in ((1, result["add"]), (-1, result["remove"])):
        assert row["contrast"] > .23 and row["herald"] > .0001
        assert row["contamination"] < .00012
        assert row["measured"][0] > 0
        assert row["measured"][0] <= row["pair"] <= row["measured"][1]
        assert sum(row["density"]) == pytest.approx(sign, abs=1e-10)
        assert row["excess"] == pytest.approx(row["exchange"]+row["electric"], abs=1e-10)
        # Replacing each uncharged vacancy by U preserves the two line energies.
        control = m.replay(size, sign, gain, vacancies=False)
        assert control["pair"] == row["pair"]
        assert control["measured"][0] < row["pair"] < control["measured"][1]
        assert mb.bounds(size, sign, gain)[0] > base[1] - .02
    # More distant charge allocations cannot lower the selected full reference.
    assert 2*base[1] < 2*(16+9)/36+1
    assert (result["add"]["excess"] < 0) == (gain == .5)
    assert result["remove"]["excess"] > result["add"]["excess"]
    if size == 12 and gain == 1:
        lower, upper = mb.polarization_bounds()
        assert lower < sum(result["add"]["density"][3:7]) < upper


def test_central_gate_on_actual_two_arm_stationary_input():
    # Build four central-label sectors directly. If centre labels coincide a
    # plain exchange contributes a diagonal offset, which the reader excludes.
    from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import medium_open
    codes, flux, flip, _, h, center = medium_open.chain(1.)
    full = []
    for sign in (0, 1):
        a = m.line(8, sign, 1.)
        words = a.arm.words
        vec = np.zeros(len(codes))
        for i, x in enumerate(words):
            for j, y in enumerate(words):
                bits = np.r_[x[::-1], 1-y]
                code = int(bits @ (1 << np.arange(16)))
                row = int(np.searchsorted(codes, code))
                assert codes[row] == code
                vec[row] = a.ground[i]*a.ground[j]
        np.testing.assert_allclose(h@vec, (2*a.energy+sign*.25)*vec, atol=1e-13)
        assert vec@(flux*vec) == pytest.approx(-sign, abs=1e-12)
        full.append(vec)
    reference, charged = full
    clock = m.replay(8, 1)
    target = reference-2*(center@reference)
    assert charged@target == pytest.approx(clock["transfer"])
    assert reference@target > .1
    assert abs(reference@(flip*target)) < 1e-12


def test_filter_from_summed_positive_times():
    a = m.line(8, 1, 1.)
    word = m.switched(tuple(map(int, m.WORDS[8, 1])))
    projected, _, _ = a.project(word)
    j = a.arm.position(word)
    parked = a.arm.cuts[j]@a.arm.cuts[j]/36
    pulse = np.exp(-1j*m.H*np.outer(np.arange(m.DURATION), a.energies-a.energy))
    phase = np.exp(-1j*m.H*m.REPEATS*(m.DURATION-1)*parked)
    actual = a.modes[j]*pulse.mean(axis=0)**m.REPEATS*phase
    np.testing.assert_allclose(projected, actual, atol=1e-13)
    # A dephased strict outcome has no cross-sector sign signal.
    with pytest.raises(ValueError, match="coherence"):
        m.readout(np.full((len(m.DELAYS), 2), m.N//2))


def test_endpoint_spectroscopy_and_work_controls():
    for length, gain in product((8, 12), (1., .5)):
        report = terminals.compare(length, gain)
        a, b, joint = report["phases"]
        assert a["gap"] == pytest.approx(b["gap"])
        assert min(a["accepted"], b["accepted"], joint["accepted"]) > .66
        bound = report["measured_interaction"]
        lo, hi = mb.interaction_bounds(length, gain)
        assert bound[0] < lo <= hi < bound[1]
        assert bound[0]*bound[1] > 0
    assert terminals.load_control()["00"] < -.74
    assert terminals.load_control()["01"] < -1.41
    with pytest.raises(ValueError, match="resolved ground"):
        terminals.decode([], .35, .29)


def test_second_launch_uses_all_native_cut_readings():
    for m_sites in (8, 12, 16):
        arm, remote, edges, colours, closed = terminals.arrangement(m_sites)
        assert not set(closed).intersection(tuple(sorted(x)) for x in edges)
        assert len(edges) == 5*m_sites//2+5
        loaded = terminals.prepare(m_sites)
        assert len(loaded) == m_sites and sum(loaded) == m_sites//2
        # The two switches use the same material reference and include
        # both terminal fields. Compare direct signed cuts for every setting.
        for d, t in product((0, 1), repeat=2):
            a = m.build(m_sites, 1-d-t, far=t)
            labels = {i: k % 3+1 for k, i in enumerate(colours)}
            labels.update({11: d*5, 8: 4, remote: t*5})
            for ix in (0, len(a.words)//2, len(a.words)-1):
                labels.update({site: 5*int(x) for site, x in zip(arm, a.words[ix])})
                field = source.transport(edges, labels)
                np.testing.assert_array_equal(a.cuts[ix], [field[e] for e in zip(arm, arm[1:])])
                assert field[10, 11] == -3*(1-d) and field[arm[-1], remote] == 3*t
