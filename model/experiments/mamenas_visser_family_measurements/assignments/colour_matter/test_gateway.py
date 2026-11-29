import json
from itertools import permutations

import numpy as np
from scipy.linalg import expm

from model.experiments.replay_comparison import check_replay

from . import __main__ as m


def exterior(v):
    out = np.zeros_like(v)
    for perm in permutations(range(3)):
        sign = round(np.linalg.det(np.eye(3)[list(perm)]))
        out += sign * v.transpose(perm)
    return out / 6


def test_arbitrary_internal_alphabet_and_finite_sign_probabilities():
    rng = np.random.default_rng(9107)
    for dim, rank in ((3, 1), (6, 20)):
        f = rng.normal(size=(dim,) * 3) + 1j * rng.normal(size=(dim,) * 3)
        f /= np.linalg.norm(f)
        a = exterior(f)
        weight = np.linalg.norm(a) ** 2
        _, ps = m.alternating(f, 12)
        first_minus = ps[1]
        for n in range(1, 7):
            np.testing.assert_allclose(
                ps[2 * n], weight + (first_minus - weight) / 4 ** (2 * n - 1)
            )
        matrix = [exterior(x.reshape((dim,) * 3)).ravel() for x in np.eye(dim**3)]
        assert round(np.trace(matrix)) == rank
        np.testing.assert_allclose(
            np.array(matrix) @ np.array(matrix), matrix, atol=1e-14
        )
    det = m.measure.DET.reshape((3,) * 3)
    np.testing.assert_allclose(exterior(det), det)


def test_detector_certificate_chart_and_full_occupation_changing_meter():
    rng = np.random.default_rng(15)
    M = rng.normal(size=(3, 3)) + 1j * rng.normal(size=(3, 3))
    U, _ = np.linalg.qr(M)
    det = m.measure.DET
    np.testing.assert_allclose(
        m.measure.tensor([U] * 3) @ det, np.linalg.det(U) * det, atol=1e-15
    )
    np.testing.assert_allclose(
        m.measure.tensor([U.conj()] * 3) @ det,
        np.linalg.det(U).conj() * det,
        atol=1e-15,
    )
    for lab in (0, 1):
        e = sum(
            (B * w) @ B.conj().T
            for B, w in zip(m.effects(lab), m.measure.tomography(), strict=True)
        )
        np.testing.assert_allclose(e, np.outer(det, det.conj()), atol=2e-13)
    src = rng.normal(size=27) + 1j * rng.normal(size=27)
    src /= np.linalg.norm(src)
    occupied = np.r_[src, 0]
    form = np.r_[det, 0]
    empty = np.eye(28)[27]
    contact = np.outer(form, empty) + np.outer(empty, form.conj())
    for tuning, mass in ((8, 8), (8, 11), (11, 11)):
        H = (
            mass * np.outer(form, form.conj())
            + tuning * np.outer(empty, empty)
            + m.COUPLING * contact
        )
        out = expm(-5j * H) @ occupied
        np.testing.assert_allclose(
            abs(out[-1]) ** 2,
            abs(np.vdot(det, src)) ** 2 * m.work_transfer(tuning, mass),
            atol=1e-14,
        )


def test_held_predictions_archive_words_controls_and_atlas():
    d = json.loads((m.HERE / "results.json").read_text())
    root = m.HERE.parents[4]
    inventory = json.loads((m.HERE / "atlas.json").read_text())
    assert set(inventory) == set("udcsbt") | {"proton", "neutron"}
    for row in inventory.values():
        assert all(
            isinstance(row[key], str) and row[key]
            for key in ("observable", "premise", "consequence", "scope", "remaining")
        )
        assert all((root / f).is_file() for f in row["theorems"])
    for total, (score, sites, word, stocks) in m.paths(d["source_excerpt"]).items():
        lot = d["lots"][str(total)]
        assert lot["addresses"] == sites and sum(word) == total
        assert tuple(sorted([sites[0][1], sites[1][1]])) in m.law.LABELLING
        assert sites[2][0] in [c for c, _ in d["source_excerpt"]["peers"]]
        np.testing.assert_allclose(
            score,
            abs(np.vdot(m.measure.DET, m.measure.tensor(stocks))) ** 2,
            atol=1e-14,
        )
        for lab in lot["labs"]:
            ctl = lab["separate_copies_control"]
            assert ctl["pinching_only_colour_first_minus_in_fixed_launches"] == 0
            assert (
                ctl["sham_records_from_separate_retained_comparator"][
                    "determinant_interval"
                ][1]
                < 0.06
            )
            assert lab["native delivered"]["terminal"]["determinant_interval"][1] < 0.06
            assert sum(ctl["fresh_full_swap_refusals_and_complete"]) == m.N
            assert sum(ctl["one_mark_reference_counts"]) == m.TAG_SHOTS
            for arm in m.ARMS[1:]:
                bank = lab[arm]
                assert sum(bank["held_refusals_and_complete"]) == m.N
                assert (
                    sum(bank["terminal_sector_words_in_held_successes"])
                    == bank["held_refusals_and_complete"][-1]
                )
                infer = m.estimate(
                    bank["training_refusals_and_complete"],
                    bank["held_refusals_and_complete"],
                )
                pred, held = (
                    infer["held_success_prediction"],
                    infer["held_success_interval"],
                )
                assert max(pred[0], held[0]) <= min(pred[1], held[1])
                f = bank["terminal"]["determinant_interval"]
                if total in (0, 3) or arm == "retained colour":
                    assert infer["colour_fidelity_lower_from_signs_if_qutrits"] > 0.9997
                    assert f[0] > 0.9949
                else:
                    assert f[1] < 1 / 3
                    lo, hi = bank["original_word_given_held"]
                    assert lo < 1 / 3 < hi
            if total in (1, 2):
                energy = lab["occupied_to_empty_meter"]
                for mode, val in energy.items():
                    check_replay(
                        m.meter_reader(val["coincident_empty_sites_and_meter_clicks"]),
                        val,
                    )
                assert energy["native idle meter"]["grid_lines"] == []
                assert energy["native idle meter"]["maximum_probability_upper"] < 0.0004
                assert energy["equal gaps"]["grid_lines"] == [8]
                assert energy["split gaps"]["grid_lines"] == [8 if total == 1 else 11]
