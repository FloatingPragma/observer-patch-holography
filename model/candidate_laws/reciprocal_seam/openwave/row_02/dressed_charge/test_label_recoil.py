"""Resolve the field environment explicitly and test the registered recoil scores."""

from itertools import product

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.row_02.dressed_charge import label_recoil as m


def test_purified_outputs_even_for_an_unknown_field():
    _, ops, pilots, _ = m.aperture()
    rng = np.random.default_rng(413)
    flags = rng.normal(size=(6, 8))+1j*rng.normal(size=(6, 8))
    flags /= np.linalg.norm(flags, axis=1)[:, None]
    gram = flags@flags.conj().T
    for theta in (.162, -.612, 1.18):
        j = m.probabilities(gram, ops, 0, theta)
        for i, sigma in enumerate((1, -1)):
            total = flags[:3]+sigma*np.exp(1j*theta)*flags[3:]
            actual = 3*m.reg.recover(*pilots, j[i])[2]
            expected = np.empty((3, 3))
            for k, h in product(range(3), repeat=2):
                out = (m.reg.W**((h-k)*m.reg.IDX))@total/6
                expected[k, h] = np.vdot(out, out).real
            np.testing.assert_allclose(actual, expected, rtol=0, atol=1e-14)
            np.testing.assert_allclose(actual.sum(axis=1), actual[0].sum(), atol=1e-14)


def test_all_waits_match_the_same_delivery_and_both_route_controls():
    spectrum, _, _, _ = m.aperture()
    for panel in m.run()["panels"]:
        n, turn = panel["wait"], panel["turn"]
        _, gram = m.clock.wait(*spectrum, n)
        keep = (gram[:3, :3].sum()+gram[3:, 3:].sum()).real/18
        overlap = [gram[3:, :3].trace()/3, gram[3:, :3].sum()/(9*keep)]
        for k in range(3):
            p, e = panel["retention"][k]
            assert abs(p-keep) < e
            for i, z in enumerate(overlap):
                z *= m.reg.W**(turn*k)
                for key, target in (("work", z.real/4), ("inverse", z.real/2),
                                    ("initial_current", z.imag/2)):
                    x, error = panel[key][k][i]
                    assert abs(x-target) < error < .1
        if n == 36:
            assert .16 < keep < .17
        if turn:
            assert panel["initial_current"][1][0][0]*turn > .4
            assert panel["initial_current"][2][0][0]*turn < -.4


def test_tied_pilots_and_missing_signed_results():
    pilot = np.tile([0, m.SHOTS//2, m.SHOTS//2], (2, 1))
    records = np.zeros((2, 3, 3), dtype=int)
    with pytest.raises(ValueError, match="Incomplete"):
        m.decode(pilot, records)
    records[0, 0, 0] = m.SHOTS
    with pytest.raises(ValueError, match="cable order"):
        m.decode(pilot, records)
