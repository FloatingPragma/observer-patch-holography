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

from . import candidate, frames, gateways, law, turns, witness

RECEIPT = json.loads(Path(__file__).with_name('results.json').read_text())


@pytest.mark.parametrize('level', ['cell', 0, 1, 2])
def test_with_no_framed_load_the_generator_is_interval_echo(level):
    board = cell() if level == 'cell' else federation(level)
    whole = candidate.generator(board)
    assert abs(whole[:board.n, :board.n] - echo.generator(board)).max() == 0
    # No one-load term couples two species, and the registers of the registered load are Interval Echo's ports.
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
    printed = re.findall(r'\((\d+), (\d+)\) \| (−?\d+)', Path(__file__).with_name('SPEC.md').read_text(encoding='utf-8'))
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
    assert laws.load(candidate.NAME).ROLE == 'experimental' and laws.main_candidate() == 'reciprocal_seam_v5'
    fillings = RECEIPT['matter']['fillings']
    assert [fillings[key]['fillings_that_also_obey_the_brackets'] for key in fillings] == [5, 11]
    assert RECEIPT['registers']['seam_register_states'] == 11 * 7 * 7


def test_one_unit_of_the_registered_load_per_port_gives_the_registered_link_table():
    for species in law.FRAMED:
        np.testing.assert_allclose(law.framed_cell_cost(species), law.cell_cost(species), rtol=0, atol=1e-12)
    for face in law.faces():
        around = sum(law.load_links()[a, b] for a, b in zip(face, face[1:] + face[:1]))
        assert around % 60 == pytest.approx(3, abs=1e-9)
    report = RECEIPT['frames']['settled_cell']
    assert report['totals_with_single_valued_frames_are_multiples_of'] == {'a': 6, 'b': 4, 'both': 12}
    assert [report['flux_per_face_in_units_of_2_pi_over_20'][s.name]['seen'] for s in law.FRAMED] == [2, 7]
    with pytest.raises(ValueError, match='multiple of twelve'):
        law.load_links(np.r_[2, np.ones(11)])
    # A cell with no registered load gives a framed load no flux: its least-cost level has one state.
    assert np.linalg.eigvalsh(law.framed_cell_cost(law.A, np.zeros(12)))[:2] == pytest.approx([0, (5 - 5 ** 0.5) / 2])


def test_the_least_cost_levels_exist_on_the_settled_cell_and_one_unit_at_a_port_acts_as_its_turn():
    report = RECEIPT['frames']['placements']
    assert report['placements_of_twelve_units_with_loads_0_1_2'] == 73789
    assert report['a']['placements_with_one_least_cost_level'] == 1
    assert report['b']['placements_with_one_least_cost_level'] == report['equal_on_opposite_ports'] == 141
    unit = frames.unit_of_registered_load()
    assert unit == RECEIPT['frames']['unit_of_registered_load']
    assert unit['twelve_effects'] == {'rank': 11, 'closure': 11, 'centre': 0, 'visible_in_records': 11}
    assert unit['directions_shared_with_the_centred_port_turns'] == 11
    assert unit['effect_of_one_unit_at_a_port_as_a_multiple_of_the_turn_of_that_port']['b'] == {
        '3': 0.0, '5': 0.0, "3'": pytest.approx(5 ** 0.5 / 50, abs=1e-6)}
    # One unit moved to a neighbouring port splits the three levels and the two levels.
    loads = frames.moved(0, 5)
    assert np.linalg.eigvalsh(law.framed_cell_cost(law.A, loads))[:3] == pytest.approx([0.617748, 0.691839, 0.777366], abs=1e-6)
    assert np.linalg.eigvalsh(law.framed_cell_cost(law.B, loads))[:2] == pytest.approx([1.174416, 1.213284], abs=1e-6)


def test_moves_of_one_unit_of_the_registered_load_are_a_weak_port_service_and_turn_the_cell():
    service = RECEIPT['frames']['port_service']
    assert service['directions_on_the_least_cost_levels']['both'] == {
        'rank': 11, 'closure': 11, 'centre': 0, 'visible_in_records': 11}
    for name in 'ab':
        weak = service['weak_against_the_level_spacing'][name]
        assert max(weak[f'seam_distance_{d}']['largest_probability_outside_the_least_cost_level'] for d in (1, 2, 3)) < 0.016
        order = service['order_of_two_moves'][name]
        assert order['mean_change_of_the_port_record_when_the_order_is_exchanged'] > 0.1
        assert order['the_least_cost_level_alone_gives_each_port_record_to_within'] < 0.03
    turned = frames.rechartings()
    assert turned == RECEIPT['frames']['rechartings']
    for name in frames.HISTORIES:
        assert turned[name]['a']['port_records_agree_to_within'] < 0.04 < turned[name]['a']['untouched_load_against_the_same_target']
        assert turned[name]['b']['port_records_agree_to_within'] < 0.09 < turned[name]['b']['untouched_load_against_the_same_target']
    repair = RECEIPT['frames']['repair']
    assert repair['runs_that_end_with_one_unit_per_port'] == repair['runs'] == 200
    assert repair['port_turns_on_the_settled_cell_rank_and_closure'] == [12, 12]
    assert all(rank < 12 for rank, _ in repair['port_turns_before_the_last_write_rank_and_closure'])


def test_the_gateway_service_keeps_totals_and_gives_the_same_records_in_every_order():
    report = RECEIPT['gateways']
    for level in gateways.LEVELS:
        entry = report[f'level_{level}']
        assert entry['rotations_realized_by_closed_paths_of_gateway_crossings'] == 60
        assert entry['charts_carry_the_gateway_port_to_its_partner']
        for run in entry['counts'].values():
            assert run['totals_kept'] and run['equal_to_the_sum_over_the_writes']
            assert run['three_random_orders_of_service_give_the_same_records']
    sphere = gateways.Sphere(0)
    assert (sphere.cells, sphere.gates) == (20, 30)
    first, last, records = gateways.run_counts(sphere, 11)
    assert gateways.complete(*last) and sum(first[0]) == sum(last[0]) and sum(first[1]) == sum(last[1])
    shared, history, norms = gateways.run_contents(sphere, 11)
    assert shared == records and max(abs(x - 1) for x in norms) < 1e-12
    assert all(len(events) == 3 * len(records) for events in history)
    assert report['level_0']['port_readings']['shared_records_equal_to_the_count_law']
    bands = report['level_2']['port_records_one_event_apart']['covariance_per_direction_of_each_band_of_port_deviations']
    assert bands['a']['3'] > 4 * bands['a']['5'] > 40 * abs(bands['a']["3'"])
    assert bands['b']["3'"] > 20 * max(abs(bands['b']['3']), abs(bands['b']['5']))


def test_one_prepared_content_persists_and_is_found_by_other_observers():
    report = RECEIPT['gateways']['one_content_in_an_empty_federation']
    assert report == gateways.contents_in_an_empty_federation()
    for level in gateways.LEVELS:
        kept, control = (report[f'level_{level}'][name] for name in ('one load of each species', 'control: two +2 loads'))
        assert kept['rounds_in_which_one_observer_holds_the_whole_block'] == [report['rounds']] * 3
        assert kept['first_round_in_which_the_block_is_gone'] == [None] * 3
        assert min(kept['observers_that_held_the_whole_block']) > 1
        assert control['first_round_in_which_the_block_is_gone'] == [1, 1, 1]


def test_the_class_of_a_content_is_the_signed_sum_of_the_registers_of_its_gateways():
    # The carried class is a function of the shared record, for every pair of contents and both values of the bit.
    blocks = [(a, b) for a in range(4) for b in range(3)]
    for (a1, b1), (a2, b2), bit in product(blocks, blocks, (0, 1)):
        record = (a1 - a2, b1 - b2, bit)
        wa = int(np.sign(record[0])) * (abs(record[0]) >= 2)
        wb = int(np.sign(record[1])) * (abs(record[1]) >= 2)
        first, second = (a1 - wa, b1 - wb), (a2 + wa, b2 + wb)
        if bit:
            first, second = second, first
        carried = gateways.twist(record)
        assert (gateways.klass(*second) - gateways.klass(a2, b2)) % 6 == carried
        assert (gateways.klass(a1, b1) - gateways.klass(*first)) % 6 == carried
    report = gateways.class_register()
    assert report == RECEIPT['gateways']['class_register']
    for level in gateways.LEVELS:
        for run in report[f'level_{level}'].values():
            assert run['ends_of_services_checked'] > 0 and run['regions_checked'] == 4 * 20 * 4 ** level
            assert run['class_differs_from_start_plus_signed_registers_at'] == 0
            assert run['carried_class_differs_from_the_change_at_an_end_at'] == 0
            assert run['class_inside_differs_from_the_registers_on_the_boundary_in'] == 0
            assert len(set(run['sum_of_all_classes_modulo_six_at_start_and_end'])) == 1
    assert report['every_write_keeps_the_class_sum'] and len(report['writes_by_classes_before_and_after']) == 21
    assert report['writes_that_make_a_conjugate_pair_from_two_contents_of_class_zero'] == 10
    assert report['writes_that_end_in_two_contents_of_class_zero'] == 0


def test_loops_of_observers_carry_rotations_of_every_order():
    expected = {0: {'1': 2, '2': 3, '3': 5, '5': 2}, 1: {'1': 12, '2': 18, '3': 12, '5': 0},
                2: {'1': 84, '2': 16, '3': 18, '5': 44}}
    for level in gateways.LEVELS:
        stored = RECEIPT['gateways'][f'level_{level}']['loops_of_observers']
        loops = gateways.loops_of_observers(gateways.Sphere(level))
        assert stored['of_five_observers'] == sum(size == 5 for size, _ in loops) == 12
        assert stored['of_six_observers'] == sum(size == 6 for size, _ in loops) == 10 * 4 ** level - 10
        assert stored['by_order_of_the_rotation_around_the_loop'] == expected[level]
        assert {str(o): sum(order == o for _, order in loops) for o in (1, 2, 3, 5)} == expected[level]


def test_the_registered_reader_finds_three_directions_in_the_port_records_of_every_species():
    report = witness.local_directions()
    assert report == RECEIPT['local_directions']
    for species in law.SPECIES:
        entry = report[species.name]
        assert entry['multiplicity_of_the_slowest_nonconstant_response'] == 3
        assert [h['independently_read_multiplicity'] for h in entry['held']] == [3, 3]
        assert entry['best_two_component_relative_gram_error'] == 0.57735
        assert entry['largest_residual_below'] == witness.BOUND
        assert entry['inverse_with_one_flux_through_every_triangle']['fitted_edges'] == 30
        assert entry['inverse_with_one_flux_through_every_triangle']['fitted_hop_angle'] == 0.0625
    assert report['registered']['registered_equal_hop_inverse'] == {
        'returns': True, 'fitted_edges': 30, 'fitted_hop_angle': 0.0625}
    assert not report['a']['registered_equal_hop_inverse']['returns']
    assert not report['b']['registered_equal_hop_inverse']['returns']
    assert [report[s.name]['inverse_with_one_flux_through_every_triangle']['fitted_flux_in_twentieths_of_a_turn']
            for s in law.SPECIES] == [0, 2, 3]
    # Control: a model class without the flux of the +2 load does not reproduce its table.
    table = np.abs(expm(-1j * law.cell_cost(law.A) / 8)) ** 2
    with pytest.raises(ValueError):
        witness.infer_with_flux(table, fluxes=(0, 1, 3, 4, 5))
    assert witness.infer_with_flux(table)[0] == 2


def test_three_components_reach_the_neighbouring_observers_for_every_species():
    report = witness.neighbour_directions()
    assert report == RECEIPT['neighbour_directions']
    assert report['registered']['equal_to_the_registered_result']
    for species in law.SPECIES:
        entry = report[species.name]
        assert entry['sender_sites'] == entry['sites_with_three_local_components'] == 9
        assert entry['inferred_edges'] == [30]
        for dwell in ('exposure_2', 'exposure_4'):
            panel = entry[dwell]
            assert panel['exact_gates_passed'] == panel['finite_count_gates_passed'] == 9
            assert panel['held_words_decoded_from_finite_counts'] == panel['held_words'] == 72
            # The gates of the frozen protocol: all three singular values resolved, two components insufficient.
            assert panel['smallest_over_largest_singular_value'][0] >= 0.05
            assert panel['two_component_relative_error'][0] > 0.05
        assert entry['exposure_2']['single_neighbours_that_resolve_three_components'] == 0
