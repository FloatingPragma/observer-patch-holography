"""Row 25 mirror record: the receipt, the fixed pre-registration, the controls, and an independent recomputation.

The independent part shares no code with mirror_record.py or with experiments/mirror_birth. It builds the weak
lines of the twelve ports from the registered frames in floats, writes the two-stock state of a strict birth
with the electric factor of each term's own flux, and finds each mirror as the port relabelling that reflects
one coordinate of the weak frame. The full exact recomputation is `mirror_record.py --verify`.
"""
import json
from fractions import Fraction
from hashlib import sha256
from itertools import product
from pathlib import Path

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, repair_terms
from model.experiments.joined_seam.current_epoch import oriented_cell_frames

HERE = Path(__file__).resolve().parent
RECEIPT = json.loads((HERE / "mirror-record.json").read_text(encoding="utf-8"))
PREREG = json.loads((HERE / "prereg.json").read_text(encoding="utf-8"))
PAULI = [np.array([[0, 1], [1, 0]], complex), np.array([[0, -1j], [1j, 0]]), np.array([[1, 0], [0, -1]], complex)]
UP, DOWN, DOUBLE, VACANT = 4, 5, 6, 0
TICKS = RECEIPT["menus"]["ticks"]
TOL = 1e-9


# ------------------------------------------------------------------ independent construction


def weak_axes():
    frame = np.array(oriented_cell_frames()[1].evalf(30), dtype=float).T          # twelve ports, three coordinates
    return frame / np.linalg.norm(frame, axis=1)[:, None]


W = weak_axes()
LINES = [(np.eye(2) + sum(c * s for c, s in zip(w, PAULI))) / 2 for w in W]        # weak line Q_p of port p


def relabelling(matrix):
    """The port relabelling p -> q with w_q = matrix w_p."""
    out = []
    for w in W:
        hits = [q for q in range(12) if np.allclose(W[q], matrix @ w, atol=1e-9)]
        assert len(hits) == 1
        out.append(hits[0])
    return out


MIRROR = {"mirror x": relabelling(np.diag([-1.0, 1.0, 1.0])), "mirror y": relabelling(np.diag([1.0, -1.0, 1.0]))}
HALF_TURN = relabelling(np.diag([-1.0, -1.0, 1.0]))


def pair_state(n, flux=0, left=DOUBLE, right=VACANT, clock=1):
    """Weak state of one coin value after the registered write and n ticks of exp(-i (h/kappa) E^2 / 2), with
    h = 1/3 and kappa = 18. Rows: stock at A (upper, lower); columns: stock at B."""
    psi = np.zeros((2, 2), complex)
    coins = set()
    for term in repair_terms(left, right, flux):
        coins.add(term.collar[0])
        if term.collar[0] == 0:
            energy = float(Fraction(term.flux)) ** 2 / (2 * 3 * 18)
            psi[term.left - UP, term.right - UP] = complex(term.amplitude) * np.exp(-1j * clock * n * energy)
    assert coins == {0, 1}
    return psi


def both_lines(psi, p, q):
    """Probability that the weak lines of port p at A and port q at B both click, summed over the two coins."""
    return 2 * float(np.real(np.einsum("ab,ac,bd,cd->", psi.conj(), LINES[p], LINES[q], psi)))


def correlation(psi, x, y):
    return 2 * float(np.real(np.einsum("ab,ac,bd,cd->", psi.conj(), PAULI[x], PAULI[y], psi)))


# ------------------------------------------------------------------ receipt and pre-registration


def test_the_preregistration_text_is_fixed():
    assert sha256((HERE / "prereg.json").read_bytes()).hexdigest() == RECEIPT["prereg_sha256"]
    assert PREREG["menus"]["ticks"] == TICKS == [0, 1, 2, 3, 6, 12, 24]
    assert PREREG["menus"]["incident_flux_thirds"] == RECEIPT["menus"]["incident_flux_thirds"] == [0, 3, -3, 17]
    assert set(PREREG["verdicts"]) == {"ODD", "EVEN", "VOID"}


def test_the_inputs_of_the_receipt_are_the_files_on_disk():
    root = HERE.parents[5]
    for path, digest in RECEIPT["inputs_sha256"].items():
        assert sha256((root / path).read_bytes()).hexdigest() == digest, path


def test_the_verdict_follows_the_preregistered_rule():
    checks = RECEIPT["instrument_checks_pass"]
    assert set(checks) == {"I1", "I2", "I3", "I4"} and all(checks.values())
    forward = [row[key]["entries_that_differ"] for row in RECEIPT["ticks_reader_M"] if row["tick"] >= 1
               for key in row if key.startswith("mirror")]
    assert RECEIPT["verdict"] == ("ODD" if any(forward) else "EVEN")
    written = RECEIPT["grade_rule"]["reading_of_the_weak_write_itself"]
    expected = "Partial" if RECEIPT["verdict"] == "ODD" and any(written.values()) else "Open"
    assert RECEIPT["grade_rule"]["proposed_local_grade"] == expected
    assert RECEIPT["numeric_decisions"] == 0


# ------------------------------------------------------------------ instrument checks and controls of the receipt


def test_tick_zero_reproduces_the_mirror_record():
    rows = RECEIPT["instrument_checks"]["I1_tick_0_reproduces_the_mirror_record"]["rows"]
    assert len(rows) == 12
    for row in rows:
        assert row["ends_kept_entries_that_differ"] == 0 and row["ends_exchanged_entries_that_differ"] == 0
        assert row["ends_kept_entries"] == {"sharp": 12544, "matter": 9952, "connected": 9848}[row["reader"]]
    for row in RECEIPT["ticks_reader_M"]:
        if row["tick"] == 0:
            assert all(row[key] == {"entries_that_differ": 0, "largest_difference": 0.0}
                       for key in row if key.startswith("mirror"))


def test_the_instrument_can_see_a_difference_and_a_proper_map_shows_none():
    checks = RECEIPT["instrument_checks"]
    planted = checks["I2_decomposition_returns_the_filed_planted_phase"]
    assert (planted["entries"], planted["entries_that_differ"], planted["largest_difference"]) == (9952, 1104, 0.125)
    assert planted["entries_where_the_decomposition_differs_from_the_direct_law"] == 0
    weakened = checks["I3_weakened_mirror_arm_is_flagged"]
    assert (weakened["entries"], weakened["entries_that_differ"]) == (9864, 896)
    proper = checks["I4_proper_half_turn_reads_no_difference"]
    assert proper["entries_with_Da"] == proper["entries_with_Db"] == proper["entries_with_Dc"] == 0


def test_the_controls_of_the_preregistration():
    controls = RECEIPT["controls"]
    assert controls["K1_readers_that_resolve_no_phase"]["pass"]
    assert controls["K2_balanced_flux"]["pass"]
    for row in controls["K2_balanced_flux"]["rows"]:
        assert row["phase_per_tick"] == "0" and len(set(abs(Fraction(x)) for x in row["flux_of_the_two_placements"])) == 1
    assert controls["K3_reversed_clock_arm"]["pass"]
    assert controls["K4_one_term_processes"]["pass"]
    for row in controls["K4_one_term_processes"]["processes"].values():
        assert row["completed_terms"] == 1 and row["entries_that_depend_on_the_tick"] == 0
        assert row["entries_that_differ_at_any_tick_both_mirrors_three_readers"] == 0
        assert row["weakened_arm_entries_that_differ_three_readers"] > 0
    assert controls["K5_changed_laws"]["pass"]


def test_reader_R_reads_the_same_axis_at_both_owners_and_is_even_in_the_phase():
    reader = RECEIPT["reader_R"]
    for row in reader["preparations"].values():
        table = row["a_b_c_of_a_plus_b_cos_chi_plus_c_sin_chi"]
        assert table["X opposite"] == table["Y opposite"] == ["1/2", "1/2", "0"] and table["Z opposite"] == ["1", "0", "0"]
        assert all(entry[2] == "0" for entry in table.values())
        for mirror in row["mirrors"].values():
            assert mirror["joint_effects_of_the_copy_equal_the_native_effects"]
            assert mirror["planted_phase_readings_that_differ"] == 0
    assert reader["every_reading_is_even_in_chi"] and not reader["positive_control_passes"]
    assert RECEIPT["controls"]["K6_registered_meter_positive_control"]["recorded_as"] == "blind to a reflection"
    # independent: aligned axes read the cosine, crossed axes read the sine
    for n in TICKS:
        psi, chi = pair_state(n), n / 12
        assert correlation(psi, 0, 0) == pytest.approx(-np.cos(chi), abs=TOL)
        assert correlation(psi, 1, 1) == pytest.approx(-np.cos(chi), abs=TOL)
        assert correlation(psi, 2, 2) == pytest.approx(-1, abs=TOL)
        assert abs(correlation(psi, 0, 1)) == pytest.approx(abs(np.sin(chi)), abs=TOL)
        assert correlation(psi, 0, 1) == pytest.approx(-correlation(psi, 1, 0), abs=TOL)
    row = {r["tick"]: r for r in reader["ticks_double_at_A_flux_0_opposite_signs_in_both_groups"]}
    for n in TICKS:
        assert row[n]["X"] == pytest.approx((1 + np.cos(n / 12)) / 2, abs=TOL) and row[n]["Z"] == 1.0


# ------------------------------------------------------------------ independent recomputation


def test_the_mirrors_are_reflections_of_the_weak_frame():
    from model.candidate_laws.reciprocal_seam.openwave.row_25.mirror_record import mirror_record as mr
    assert MIRROR["mirror x"] == list(mr.C.MIRROR_X) and MIRROR["mirror y"] == list(mr.C.MIRROR_Y)
    assert HALF_TURN == list(mr.C.HALF_TURN_Z)
    heights = W[:, 2]
    for sigma in (*MIRROR.values(), HALF_TURN):
        assert np.allclose(heights[sigma], heights)                  # each keeps the height along the electric axis


def test_the_phase_per_tick_follows_the_flux_of_the_two_placements():
    table = RECEIPT["phase"]["phase_per_tick_radians"]
    for name, (left, right) in {"DV": (DOUBLE, VACANT), "VD": (VACANT, DOUBLE)}.items():
        for key, value in table[name].items():
            flux = Fraction(key.split()[-1])
            terms = {(t.left, t.right): Fraction(t.flux) for t in repair_terms(left, right, flux)}
            assert CHARGE_THIRDS[UP] - CHARGE_THIRDS[DOWN] == 3
            chi = -(terms[(DOWN, UP)] ** 2 - terms[(UP, DOWN)] ** 2) / 108
            assert Fraction(value) == chi
    assert table["DV"]["0"] == "1/12" and table["DV"]["balanced -3/2"] == "0" and table["VD"]["balanced 3/2"] == "0"


def test_the_named_reading_by_an_independent_route():
    named = RECEIPT["named_reading"]
    sigma = MIRROR["mirror x"]
    assert named["group_2"].startswith(f"port-frame {sigma[1]} at A and {sigma[4]} at B")
    for row in named["ticks"]:
        n = row["tick"]
        assert both_lines(pair_state(n), 1, 4) == pytest.approx(row["group_1"], abs=TOL)
        assert both_lines(pair_state(n), sigma[1], sigma[4]) == pytest.approx(row["group_2"], abs=TOL)
        assert both_lines(pair_state(n, clock=-1), sigma[1], sigma[4]) == pytest.approx(row["group_2_reversed_clock"], abs=TOL)
        assert row["group_2_reversed_clock"] == pytest.approx(row["group_1"], abs=TOL)
        assert (row["group_1"] == pytest.approx(row["group_2"], abs=TOL)) == (n == 0)


def test_port_frame_pairs_by_an_independent_route():
    block = RECEIPT["port_frame_pairs_mirror_x_double_at_A"]
    by_tick = {r["tick"]: r["largest_difference"] for r in block["largest_difference_of_the_both_lines_reading_by_tick"]}
    for name, sigma in MIRROR.items():
        for n in TICKS:
            psi, back = pair_state(n), pair_state(n, clock=-1)
            gaps = [both_lines(psi, p, q) - both_lines(psi, sigma[p], sigma[q]) for p, q in product(range(12), repeat=2)]
            if name == "mirror x":
                assert max(map(abs, gaps)) == pytest.approx(by_tick[n], abs=TOL)
                if n == 1:
                    assert sum(abs(g) > 1e-12 for g in gaps) == block["pairs_whose_both_lines_reading_differs_at_a_nonzero_phase"]
            assert (max(map(abs, gaps)) < TOL) == (n == 0)
            # reversed clock: the copy reads the native counts
            assert max(abs(both_lines(psi, p, q) - both_lines(back, sigma[p], sigma[q]))
                       for p, q in product(range(12), repeat=2)) < TOL
            # proper half turn: no difference at any tick
            assert max(abs(both_lines(psi, p, q) - both_lines(psi, HALF_TURN[p], HALF_TURN[q]))
                       for p, q in product(range(12), repeat=2)) < TOL


def test_the_difference_follows_the_field_energy_of_the_two_placements():
    sigma = MIRROR["mirror x"]

    def gap(n, flux, left=DOUBLE, right=VACANT):
        psi = pair_state(n, flux, left, right)
        return both_lines(psi, 1, 4) - both_lines(psi, sigma[1], sigma[4])
    for n in TICKS[1:]:
        assert abs(gap(n, Fraction(-3, 2))) < TOL                    # balanced flux: equal E^2, the write unchanged
        assert abs(gap(n, Fraction(3, 2), VACANT, DOUBLE)) < TOL
        assert gap(n, 0) == pytest.approx(-gap(n, -3), abs=TOL)      # the sense follows the sign of 3 + 2f
    assert gap(1, 0) != pytest.approx(0, abs=1e-6)


def test_a_weakened_mirror_arm_is_seen_at_tick_zero():
    sigma = list(MIRROR["mirror x"])
    sigma[1], sigma[5] = sigma[5], sigma[1]
    psi = pair_state(0)
    assert max(abs(both_lines(psi, p, q) - both_lines(psi, sigma[p], sigma[q]))
               for p, q in product(range(12), repeat=2)) > 0.01


def test_the_conjugate_law_reverses_the_difference():
    counts = RECEIPT["controls"]["K5_changed_laws"]
    conjugate = counts["conjugate_projectors"]
    assert conjugate["Dc_exact_negative_of_registered"] == counts["registered_law_entries_with_Dc"] > 0
    assert conjugate["Dc_equal_to_registered"] == conjugate["Dc_other"] == conjugate["Da_or_Db_nonzero"] == 0
    sigma, psi = MIRROR["mirror x"], pair_state(3)
    conj = [line.conj() for line in LINES]

    def gap(lines, p, q):
        value = lambda a, b: 2 * float(np.real(np.einsum("ab,ac,bd,cd->", psi.conj(), lines[a], lines[b], psi)))
        return value(p, q) - value(sigma[p], sigma[q])
    for p, q in product(range(12), repeat=2):
        assert gap(conj, p, q) == pytest.approx(-gap(LINES, p, q), abs=TOL)
