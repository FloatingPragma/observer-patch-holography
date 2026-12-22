"""Independent finite checks of mirrored probability and material-charge records."""
import itertools
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from . import experiment as ex


def test_actual_inversion_covers_every_ordered_link_and_both_material_frames():
    points, pairs = ex.geometry()
    registered = {(a,b) for a,b in law.LABELLING} | {(b,a) for a,b in law.LABELLING}
    assert len(pairs) == 30 and {e for pair in pairs for e in pair} == registered
    for (a,b), (i,j) in pairs:
        np.testing.assert_array_equal(points[[a,b]], -points[[i,j]])
        for coords in law.port_vectors():
            np.testing.assert_array_equal(coords[[a,b]], -coords[[i,j]])
        for x,y in ((a,b),(i,j)):
            for p,q in ((x,y),(y,x)):
                for s in (0., .6364, np.sqrt(2)):
                    for op in law.seam_kraus((p,q), s):
                        np.testing.assert_allclose(op.imag, 0, atol=2e-15)


def test_one_contact_law_agrees_with_destructive_swap_and_full_two_site_readers():
    edge = (0, 1)
    coords = law.port_vectors()[0]
    axis = coords[1] - coords[0]
    axis /= np.linalg.norm(axis)
    swap = np.eye(36).reshape(6, 6, 36).swapaxes(0, 1).reshape(36, 36)
    ab_minus = (np.eye(36) - swap)/2
    for h, mode, direction in itertools.product(ex.SOURCE_SIGNS, ex.SETTINGS, ex.DIRECTIONS):
        s = ex.embed(ex.spin(axis)[1-h], 0)
        ref = ex.screen(mode, axis, direction)
        b = ex.embed(ref, 0)
        initial = np.kron(s,b)
        firing = np.trace(ab_minus @ initial).real
        src_read = [ex.embed(e, 0) for e in ex.spin(axis)] + [law.SECTORS[1]]
        far_read = [b, law.SECTORS[0]-b, law.SECTORS[1]]
        out = []
        for probability, contrast in ((1-firing,0.),(firing,ex.FIRING)):
            joint = law.channel(law.pair_kraus(law.seam_kraus(edge, contrast)), initial)
            out.append([[probability * np.trace(joint @ np.kron(e,f)).real for f in far_read] for e in src_read])
        np.testing.assert_allclose(ex.branch_probabilities(edge, axis, h, ref, 1), out, atol=2e-15)


def test_conjugate_stocks_have_the_same_real_receiver_on_every_word():
    rng = np.random.default_rng(571)
    points, pairs = ex.geometry()
    for pair in pairs:
        v = points[pair[0][1]] - points[pair[0][0]]
        v /= np.linalg.norm(v)
        w = rng.normal(size=3)
        w /= np.linalg.norm(w)
        blank = np.outer(w, w)
        src, _, conj = ex.spin(v)
        np.testing.assert_allclose(src.conj(), conj, atol=1e-15)
        np.testing.assert_allclose(np.trace(src @ blank).real, (1-(v @ w)**2)/2, atol=2e-15)
        for edge in pair:
            first, second = [ex.branch_probabilities(edge, v, h, blank, 4) for h in ex.SOURCE_SIGNS]
            np.testing.assert_allclose(first.sum(axis=1), second.sum(axis=1), atol=3e-15)
            np.testing.assert_allclose(first.sum(), 1., atol=3e-15)
            np.testing.assert_allclose(first[:, [2, 1, 0, 3], :], second, atol=3e-15)


def test_transported_tag_compares_both_endpoints_on_the_same_launch():
    edge = (0, 1)
    n = np.array([1., 2., -3.])/np.sqrt(14)
    for h, d in itertools.product(ex.SOURCE_SIGNS, ex.DIRECTIONS):
        raw = ex.transfer_probabilities(edge, n, h, d*n, False)
        np.testing.assert_allclose(raw[:, 1, 0], .5, atol=1e-14)
        np.testing.assert_allclose(raw[:, 0, 1], 0., atol=1e-14)
        changed = ex.transfer_probabilities(edge, n, h, d*n, True)
        np.testing.assert_allclose(changed[:, 0, 1], [0., .5*int(h==d)], atol=1e-14)
        np.testing.assert_allclose(changed.sum(axis=(1,2)), [.5,.5], atol=1e-14)


def test_tilted_axial_screen_and_service_flips_even_when_the_mirror_signal_is_real():
    points, pairs = ex.geometry()
    largest = 0.
    for e, mirrored in pairs:
        n = points[e[1]] - points[e[0]]
        n /= np.linalg.norm(n)
        for contrast in (0., .71, ex.FIRING):
            for i in (0, 1):
                ordinary = law.seam_kraus(e[::-1], contrast)[i]
                actual_mirror = law.seam_kraus(mirrored, contrast)[i]
                np.testing.assert_allclose(actual_mirror, ordinary.conj().T, atol=2e-15)
        pair_A = []
        for reversed_order, s in ((False, 0), (False, 2), (True, 0)):
            screen = ex.spin(ex.LINE)[s]
            rates = [[ex.branch_probabilities(edge[::-1] if reversed_order else edge, n, h, screen, 4)[:, :, 1].sum()
                      for h in ex.SOURCE_SIGNS] for edge in (e, mirrored)]
            pair_A.append(ex.asymmetry(np.array(rates))[0])
        np.testing.assert_allclose(pair_A[1:], [-pair_A[0]]*2, atol=5e-15)
        largest = max(largest, abs(pair_A[0]))
    assert largest > .01


def test_all_archived_banks_include_idle_trials_and_the_paired_controls():
    record = json.loads(Path(__file__).with_name("results.json").read_text())
    for lab in record["labs"]:
        for item in lab["links"]:
            assert item["launch_spin"]["1"] == [ex.SHOTS, 0, 0, 0]
            assert item["launch_spin"]["-1"] == [0, 0, ex.SHOTS, 0]
            for k, row in item["visits"].items():
                for mode, case in row.items():
                    raw = ex.unpack(case["counts"])
                    assert raw.shape == (2,2,2**int(k),4,3)
                    np.testing.assert_array_equal(raw.sum(axis=(2,3,4)), np.full((2, 2), ex.SHOTS))
                    rates = raw[:, :, :, :, 1].sum(axis=(2,3))/ex.SHOTS
                    np.testing.assert_allclose(ex.asymmetry(rates)[0], case["spin_direction_A"], atol=1e-12)
                    lo, hi = case["A_simultaneous_99"]
                    assert lo <= case["exact_spin_direction_A"] <= hi
                    if mode == "helicity_polarimeter":
                        assert hi < -.15
                    else:
                        assert lo <= 0 <= hi
            ctrl = item["joint_tag_transfer"]
            np.testing.assert_allclose(ctrl["native"]["transported_sector_rates"], 0)
            lo, hi = ctrl["selective_exchange"]["A_simultaneous_99"]
            assert lo < .5 < hi

