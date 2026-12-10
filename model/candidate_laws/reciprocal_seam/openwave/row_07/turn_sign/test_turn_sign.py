"""Receipt, controls and a float second method for the full-turn readings of the registered one-cell code."""
import copy
import json

import numpy as np
import pytest

from model.candidate_laws.reciprocal_seam.openwave.premises.spin_and_exchange import lifts as registered
from model.candidate_laws.reciprocal_seam.openwave.receipts import matches
from model.candidate_laws.reciprocal_seam.openwave.row_07.turn_sign import turn_sign as ts
from model.experiments.joined_seam.current_epoch import oriented_cell_frames

LOWER = 4                      # index of the weak lower level in the five-level code
SIGMA = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]], complex)
KEEPING_MAP = (11, 2, 1, 8, 7, 10, 9, 4, 3, 6, 5, 0)


@pytest.fixture(scope="module")
def result():
    return ts.report()


@pytest.fixture(scope="module")
def floats():
    """The float replica of the registered lines of make_tables.py, with the certificate rows."""
    rot, generators = registered.registered_float_turns()
    v = np.array(oriented_cell_frames()[0].evalf(), dtype=float).T
    v /= np.linalg.norm(v, axis=1)[:, None]
    opposite = [int(np.argmin(np.linalg.norm(v + x, axis=1))) for x in v]
    cert = json.loads((ts.ROOT / ts.RS / "coupled/gauge/atomic-rechart.json").read_bytes())
    rows = [(tuple(r["map"]), [tuple(w) for w in r["vertex_generator_words"]])
            for r in cert["port_maps_and_native_word_witnesses"]]
    planted = [np.cos(np.pi / 5) * np.eye(2) - 1j * np.sin(np.pi / 5) * np.einsum("i,ijk->jk", x, SIGMA) for x in v]
    return rot, generators, v, opposite, rows, planted


def lift(turns, word, size):
    u = np.eye(size, dtype=complex)
    for p in word:
        u = turns[p] @ u
    return u


def sign(block):
    n = len(block)
    for s in (1, -1):
        if np.max(abs(block - s * np.eye(n))) < 1e-9:
            return s
    return None


# ------------------------------------------------------------------ receipt and pre-registration
def test_the_preregistration_is_the_registered_text():
    assert ts.preregistration_sha256() == ts.PREREG_SHA256


def test_the_receipt_is_reproduced(result):
    assert matches(ts.OUT, result)


# ------------------------------------------------------------------ controls
def test_k1_the_planted_record_reads_the_full_turn_sign(result):
    k1 = result["controls"]["K1_planted_type_2"]
    assert k1["ports_reading_minus_one_after_one_turn_and_plus_one_after_two"] == 12
    assert k1["ports_where_its_bloch_vector_follows_the_port_map_of_the_vertex_turn"] == 12
    assert k1["passes"]


def test_k2_the_polar_control_returns_after_one_turn(result):
    assert result["controls"]["K2_polar"] == {"ports_reading_cos_j_36deg": 12, "passes": True}
    for port in result["T1_registered_two_pulse_family"]["ports"]:
        assert port["polar_c_at_half_one_two_turns"] == ["-1", "1", "1"]


def test_k3_the_operation_is_the_registered_one(result):
    k3 = result["controls"]["K3_registered_replica"]
    assert k3["vertex_turns_within_1e-12_of_the_float_replica_of_make_tables"] and k3["generators_within_1e-12"]
    assert (k3["lifts_covariant"], k3["lifts_unit_determinant"], k3["passes"]) == (120, 120, True)


def test_k4_the_fixed_charge_reading_can_fail(result):
    f = result["F_fixed_charge"]
    assert result["controls"]["K4_fixed_charge_reader"] == {"half_turn_lifts_that_fail_it": 28, "passes": True}
    assert (f["half_turn_lifts"], f["lifts_that_keep_the_charge"]) == (30, 2)
    assert f["maps_that_keep_the_charge"] == [KEEPING_MAP]
    for k in f["charge_keeping_lifts"]:      # sharp at the end of the half-turn, unsharp inside the word
        inside = k["lower_reads_minus_e_after_each_vertex_turn_of_one_half_turn"]
        assert inside[-1] == "1" and inside[:3] == ["3/4", "1/2", "1/4"]


# ------------------------------------------------------------------ the readings, by a float second method
def test_five_registered_vertex_turns_read_plus_one_where_the_planted_record_reads_minus_one(floats):
    rot, _, _, _, _, planted = floats
    for p in range(12):
        assert sign(np.linalg.matrix_power(rot[p], 5)) == 1
        assert sign(np.linalg.matrix_power(planted[p], 5)) == -1
        assert sign(np.linalg.matrix_power(planted[p], 10)) == 1


def test_the_generator_of_the_registered_turn_is_integer_on_the_weak_pair(floats):
    _, generators, v, opposite, _, _ = floats
    for p in range(12):
        g = generators[p] - generators[opposite[p]]
        assert np.max(abs(generators[p] @ generators[opposite[p]] - generators[opposite[p]] @ generators[p])) < 1e-12
        assert np.allclose(np.linalg.eigvalsh(g[3:, 3:]), [-1, 1])
        assert np.allclose(np.linalg.eigvalsh(g[:3, :3]), [-1, 0, 1])
        values, vectors = np.linalg.eigh(g)

        def family(t):
            return (vectors * np.exp(1j * t * values)) @ vectors.conj().T
        assert sign(family(2 * np.pi)) == 1                                   # one full sky turn
        half = family(np.pi)
        assert sign(half[3:, 3:]) == -1 and sign(half[:3, :3]) is None        # the half sky turn
        assert np.allclose(half[:3, :3], 2 * np.outer(v[p], v[p]) - np.eye(3))
        assert np.isclose(family(2 * np.pi / 5)[3:, 3:].trace().real, (np.sqrt(5) - 1) / 2)


def test_full_turn_signs_of_the_certificate_lifts(floats, result):
    rot, generators, _, _, rows, planted = floats
    counts = {1: 0, -1: 0}
    table = {(a, b): 0 for a in (1, -1) for b in (1, -1)}
    rule = 0
    for g, words in rows:
        n = ts.order(g)
        for word in words:
            u = lift(rot, word, 5)
            assert np.max(abs(u @ generators @ u.conj().T - generators[list(g)])) < 1e-9
            full = np.linalg.matrix_power(u, n)
            assert sign(full[:3, :3]) == 1
            weak = sign(full[3:, 3:])
            spinor = sign(np.linalg.matrix_power(lift(planted, word, 2), n))
            rule += weak == spinor * (-1) ** (len(word) * n)
            if n > 1:
                counts[weak] += 1
                table[(spinor, weak)] += 1
    t2, p = result["T2_powers_of_the_certificate_lifts"], result["P_planted_record_along_the_same_words"]
    assert (counts[1], counts[-1]) == (t2["lifts_reading_plus_one"], t2["lifts_reading_minus_one"]) == (44, 74)
    assert table[(-1, -1)] == p["planted_minus_one_and_lower_minus_one"] == 46
    assert table[(-1, 1)] == p["planted_minus_one_and_lower_plus_one"] == 10
    assert table[(1, -1)] == p["planted_plus_one_and_lower_minus_one"] == 28
    assert table[(1, 1)] == p["planted_plus_one_and_lower_plus_one"] == 34
    assert rule == 120 == p["words_of_120_where_the_lower_sign_is_the_planted_sign_times_minus_one_to_the_number_of_vertex_turns"]


def test_the_charge_keeping_half_turn_and_its_relift(floats):
    rot, generators, _, _, rows, _ = floats
    words = next(w for g, w in rows if g == KEEPING_MAP)
    central = np.diag(np.exp(1j * np.pi / 4 * np.diag(generators.sum(axis=0)).real))
    assert np.allclose(np.diag(generators.sum(axis=0)), [4, 4, 4, -6, -6])
    assert np.allclose(np.diag(central), [-1, -1, -1, 1j, 1j])
    for word in words:
        u = lift(rot, word, 5)
        assert np.isclose(abs(u[LOWER, LOWER]), 1)
        assert np.isclose(np.linalg.matrix_power(u, 2)[LOWER, LOWER], -1)
        assert sign(np.linalg.matrix_power(u, 4)) == 1
        relift = u @ central
        assert np.max(abs(relift @ generators @ relift.conj().T - generators[list(KEEPING_MAP)])) < 1e-9
        assert np.isclose(np.linalg.det(relift), 1)
        assert np.isclose(np.linalg.matrix_power(relift, 2)[LOWER, LOWER], 1)


# ------------------------------------------------------------------ criteria and the decision rule
def sections(result):
    keys = ("T1_registered_two_pulse_family", "T2_powers_of_the_certificate_lifts",
            "T3_one_exposure_of_the_registered_generator", "F_fixed_charge", "D_port_sum_and_relift",
            "E_half_sky_turn", "J_generator_of_the_registered_turn", "records_on_file")
    return [copy.deepcopy(result[k]) for k in keys]


def test_the_criteria_of_the_run(result):
    c = result["criteria"]
    assert c["a1_reading_exists"]
    assert not c["a2_sign_belongs_to_the_turn"] and not any(c["a2_parts"].values())
    assert not c["a3_sign_survives_a_covariant_relift"] and not c["a4_sign_on_the_load_one_levels"]
    assert (c["clause_a"], c["b_half_turn"]) == ("DECLARED BY THE LIFT", "DECLARED IDENTITY")
    assert not c["b_native_reading_on_file_returns_under_the_half_turn"] and not c["c06_half_unit"]
    assert c["row_07_local_grade_the_record_proposes"] == c["row_06_local_grade_the_record_proposes"] == "Open"
    assert ts.criteria(*sections(result)) == c


def test_the_verdict_follows_the_readings(result):
    t1, t2, t3, f, d, e, j, filed = sections(result)
    t1["ports_where_the_lower_single_reads_minus_one_after_one_full_turn"] = 12
    t2["lifts_reading_minus_one"] = t2["lifts_read"] = 118
    t3["lower_c_after_the_full_exposure_by_port"] = ["-1"] * 12
    for r in d["charge_keeping_half_turn_relifted_by_the_45deg_exposure"]:
        r["amplitude_after_1_and_2_half_turns"]["lower"][1] = "-1"
    moved = ts.criteria(t1, t2, t3, f, d, e, j, filed)
    assert moved["a2_sign_belongs_to_the_turn"] and moved["a3_sign_survives_a_covariant_relift"]
    assert moved["clause_a"] == "READING ON THE WEAK PAIR ONLY"       # the case prereg.json does not name

    f["charge_keeping_lifts"] = []
    assert ts.criteria(t1, t2, t3, f, d, e, j, filed)["clause_a"] == "NOT SHOWN"


def test_a1_and_a4_exclude_each_other(result):
    """a1 takes the colour levels as polar control (+1) and a4 asks -1 on them: no reading passes both."""
    t1, t2, t3, f, d, e, j, filed = sections(result)
    for k in f["charge_keeping_lifts"]:
        for colour in ("colour_1", "colour_2", "colour_3"):
            k["amplitude_after_1_2_3_4_half_turns"][colour][1] = "-1"
    tampered = ts.criteria(t1, t2, t3, f, d, e, j, filed)
    assert not tampered["a1_reading_exists"] and not tampered["a4_sign_on_the_load_one_levels"]


def test_the_grades_can_move(result):
    t1, t2, t3, f, d, e, j, filed = sections(result)
    e["classification"] = "STATE-DEPENDENT"
    filed["six_ring_opposite_mismatch_thirds_updates_0_to_6"] = ["0"] * 7
    j["ports_where_it_reads_plus_half_and_minus_half_on_the_weak_pair"] = 12
    j["trace_of_the_weak_block_of_the_registered_vertex_turn"] = ["1/2 + 1/2*sqrt(5)"]
    moved = ts.criteria(t1, t2, t3, f, d, e, j, filed)
    assert moved["row_07_local_grade_the_record_proposes"] == "Partial"
    assert moved["row_06_local_grade_the_record_proposes"] == "Partial"
