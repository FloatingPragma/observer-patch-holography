"""Frame transport: the identity with Interval Echo, the single-cell results and the stored receipt."""
import json
import re
from itertools import combinations, product
from pathlib import Path

import numpy as np
import pytest
from scipy.linalg import expm

from model.candidate_laws.contrast_memory_spherical_v1 import law as registered
from model.candidate_laws.interval_echo import candidate as echo
from model.evaluation import evaluate, repair_band
from model.executable_model import cell, federation, laws, rotations

from . import candidate, law, turns, witness

RECEIPT = json.loads(Path(__file__).with_name('results.json').read_text())


@pytest.mark.parametrize('level', ['cell', 0, 1, 2])
def test_with_no_framed_load_the_generator_is_interval_echo(level):
    board = cell() if level == 'cell' else federation(level)
    whole = candidate.generator(board)
    assert abs(whole[:board.n, :board.n] - echo.generator(board)).max() == 0
    # No term couples two species, and the registers of the registered load are Interval Echo's ports.
    assert whole[:board.n, board.n:].nnz == 0 and whole[board.n:2 * board.n, 2 * board.n:].nnz == 0
    assert candidate.basis(board)[:board.n] == [(*label, 0) for label in echo.basis(board)]


def test_the_registered_load_has_the_registered_seam_and_an_idle_framed_seam_stays_blank():
    plain = law.seam(law.REGISTERED, 0, 1)
    exchange, contrast = registered.local_term_parts()
    np.testing.assert_allclose(plain.W, registered.write(), rtol=0, atol=1e-15)
    np.testing.assert_allclose(plain.U, registered.echo(), rtol=0, atol=1e-15)
    np.testing.assert_allclose(plain.h, exchange + law.KAPPA * contrast, rtol=0, atol=1e-13)
    for g in rotations():
        assert np.array_equal(candidate.represent(g, cell())[:12, :12], echo.represent(g, cell()))
    for species in law.FRAMED:
        for a, b in witness.DIRECTED:
            q = law.seam(species, a, b)
            blank = np.eye(q.dim)[:, 0]
            assert not np.any(q.h @ blank)
            np.testing.assert_allclose(q.U @ (q.U @ blank), blank, rtol=0, atol=1e-14)
    assert RECEIPT['interval_echo_identity']['one_load_generator_minus_interval_echo'] == {
        'one cell': 0.0, '20 cells': 0.0, '80 cells': 0.0, '320 cells': 0.0}


def test_the_link_field_puts_eleven_units_through_every_face_for_a_unit_port_load():
    assert np.array_equal(law.UNIT_LINKS, -law.UNIT_LINKS.T)
    # The table of the specification is the table of the law.
    printed = re.findall(r'\((\d+), (\d+)\) \| (−?\d+)', Path(__file__).with_name('SPEC.md').read_text())
    assert [(int(a), int(b)) for a, b, _ in sorted(printed, key=lambda row: (int(row[0]), int(row[1])))] == sorted(
        cell().seams)
    assert all(law.UNIT_LINKS[int(a), int(b)] == int(units.replace('−', '-')) for a, b, units in printed)
    for face in law.faces():
        around = sum(law.link_units(a, b) for a, b in zip(face, face[1:] + face[:1]))
        assert around % law.MOD == law.LINK_FLUX
    assert [s.flux for s in law.SPECIES] == [0, 2, 7]
    assert law.link_units(0, 13) == 0
    assert all(law.phase(-k) == np.conj(law.phase(k)) for k in range(law.MOD))
    assert [law.phase(k) for k in (0, 5, 10, 15)] == [1, 1j, -1, -1j]


def test_framed_loads_have_three_and_two_states_of_least_seam_cost():
    assert [basis.shape[1] for _, basis in turns.levels(law.REGISTERED)] == [1, 3, 5, 3]
    assert [basis.shape[1] for _, basis in turns.levels(law.A)] == [3, 5, 4]
    assert [basis.shape[1] for _, basis in turns.levels(law.B)] == [2, 6, 4]
    golden = (1 + np.sqrt(5)) / 2
    assert turns.levels(law.A)[0][0] == pytest.approx((3 - golden) / 2, abs=1e-12)
    assert turns.levels(law.B)[0][0] == pytest.approx(1.185672, abs=5e-7)
    assert RECEIPT['port_turn_service']['least_cost_levels'] == {
        'a': {'cost': 0.690983, 'states': 3}, 'b': {'cost': 1.185672, 'states': 2}}


def test_twelve_port_turns_are_independent_and_close():
    generators = turns.port_turns()
    assert turns.describe(generators) == {'rank': 12, 'closure': 12, 'centre': 1, 'visible_in_records': 12}
    anti = [-1j * t for t in generators]
    span = turns.coordinates(turns.independent(anti))
    for x, y in combinations(anti, 2):
        bracket = turns.coordinates([x @ y - y @ x])[0]
        assert np.linalg.norm(bracket - span.T @ (span @ bracket)) < 1e-12
    form = np.array([[np.trace(x @ y).real for y in generators] for x in generators])
    assert np.linalg.eigvalsh(form)[[0, -1]] == pytest.approx([0.1, 2.5], abs=1e-12)
    assert max(abs(np.trace(t)) for t in generators) < 1e-12
    np.testing.assert_allclose(sum(generators), np.diag([2, 2, 2, -3, -3]), rtol=0, atol=1e-12)
    for g in rotations():
        u = turns.rotation_on_code(g)
        np.testing.assert_allclose(u.conj().T @ u, np.eye(5), rtol=0, atol=1e-12)
        for p in range(12):
            np.testing.assert_allclose(u @ generators[p] @ u.conj().T, generators[g[p]], rtol=0, atol=1e-12)
    # One species alone has nine and four directions: the twelve need both framed loads.
    assert turns.describe(turns.port_turns((law.A,)))['rank'] == 9
    assert turns.describe(turns.port_turns((law.B,)))['rank'] == 4


def test_the_central_words_that_act_as_the_identity_form_one_cyclic_group_of_order_six():
    _, (centre, weak, circle), coefficients, residual = turns.central_generators()
    assert residual < 1e-12 and coefficients.shape == (3, 12)
    words = {}
    for a, b, c in product(range(3), range(2), range(6)):
        words[a, b, c] = expm(1j * np.pi / 3 * c * circle) @ expm(2j * np.pi * b * weak) @ expm(2j * np.pi * a * centre)
    kernel = [word for word, u in words.items() if np.linalg.norm(u - np.eye(5), 2) < 1e-10]
    assert kernel == sorted({((2 * k) % 3, k % 2, k % 6) for k in range(6)}) and len(kernel) == 6
    assert all(np.linalg.norm(words[word] - np.eye(5), 2) > 0.9 for word in words if word not in kernel)
    # The weak full turn alone is the sign of the two levels. In Interval Echo's test it is the identity.
    np.testing.assert_allclose(words[0, 1, 0], np.diag([1, 1, 1, -1, -1]), rtol=0, atol=1e-12)
    report = RECEIPT['central_words']
    assert report['order_of_the_group_of_identity_words'] == 6
    assert report['schedules']['2048']['identity_words'] == [list(word) for word in kernel]
    assert report['records_on_a_load_shared_by_two_cells']['words_that_change_a_port_reading'] == 30


def test_species_keyed_registers_pass_the_carrier_checks_with_products_compared_for_each_species():
    checks = evaluate.carrier_checks(candidate)
    assert {key: check['status'] for key, check in checks.items()} == {
        'native_cell': 'pass', 'hermitian': 'pass', 'locality': 'pass', 'rotations': 'pass',
        'rank_three_response': 'pass', 'federation': 'pass'}
    assert checks['hermitian']['detail'] == 'largest asymmetry 0.0e+00'
    assert checks['rotations']['detail'].endswith('(largest defect below 1.0e-12)')
    # The first level above the lowest is the three-state level of the load of port load +2.
    assert checks['rank_three_response']['detail'].startswith('levels above the lowest: 0.690983 x3, 1.185672 x2')
    by_species = RECEIPT['harness_by_species']
    assert [by_species[s.name]['rank_three_response'] for s in law.SPECIES] == ['pass', 'fail', 'fail']
    assert by_species['whole_sector_without_agreement_energy_on_the_framed_loads']['rank_three_response'] == 'fail'
    # Two perpendicular half-turns commute up to +1 on two species and -1 on the third.
    products = RECEIPT['rotation_products']
    assert products['sign_between_the_two_orders_of_such_a_pair'] == {'registered': [1], 'a': [1], 'b': [-1]}
    assert products['product_phase_defect_across_all_registers'] == 2.0


def test_the_band_witness_holds_on_the_registered_load_and_stops_on_each_framed_load():
    archive = json.loads(Path(repair_band.__file__).with_suffix('.json').read_text())
    row = repair_band.measure(candidate)
    assert row['port_to_candidate_map'] == 'ports of species 0' and row['lifted_rank'] == 3
    assert row['one_load_scalar_offset'] == archive['interval_echo']['one_load_scalar_offset'] == 48
    alone = repair_band.measure(candidate.sector(law.REGISTERED))
    assert {k: v for k, v in alone.items() if k != 'frobenius_errors'} == {
        k: v for k, v in archive['interval_echo'].items() if k != 'frobenius_errors'}
    for species in law.FRAMED:
        with pytest.raises(ArithmeticError, match='levels above the lowest'):
            repair_band.measure(candidate.sector(species))
    assert [RECEIPT['band'][s.name]['intertwiners_that_carry_the_slow_band'] for s in law.SPECIES] == [9, 0, 0]


def test_several_loads_under_exclusion_are_fermionic_modes_of_the_one_load_generator():
    for species in law.FRAMED:
        one = law.one_load_generator(cell(), species).toarray()
        np.testing.assert_allclose(law.ExclusionSector(species, 1).hamiltonian(), one, rtol=0, atol=1e-13)
        levels = np.linalg.eigvalsh(law.cell_cost(species))
        pairs = sorted(x + y for x, y in combinations(levels, 2))
        np.testing.assert_allclose(np.linalg.eigvalsh(law.ExclusionSector(species, 2).hamiltonian(0.0)), pairs,
                                   rtol=0, atol=1e-12)
        seam = law.seam(species, 0, 1)
        assert seam.T[3, 3] == -1 and len(seam.labels) == 6 and seam.dim == 28


def test_the_stored_receipt_is_reproduced_and_the_candidate_is_registered():
    assert candidate.run(['--check']) == 0
    assert laws.load(candidate.NAME).ROLE == 'experimental' and laws.main_candidate() == echo.NAME
    fillings = RECEIPT['matter']['fillings']
    assert [fillings[key]['fillings_that_also_obey_the_brackets'] for key in fillings] == [5, 11]
    assert RECEIPT['registers']['seam_register_states'] == 11 * 7 * 7
