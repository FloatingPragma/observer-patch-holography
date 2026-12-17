"""The evaluation rejects laws off the fixed carrier, nonlocal or asymmetric laws and hardcoded outcomes."""
from __future__ import annotations

import re
from types import SimpleNamespace

import numpy as np
import pytest

from model.executable_model import CELL_SEAMS, carrier, laws

from . import evaluate as ev


def toy(H, seams=CELL_SEAMS, parameters=None, response=None):
    """A one-port-per-register law on the cell with the generator H."""
    cell = carrier.cell()

    def represent(rotation, car=None):
        P = np.zeros((12, 12))
        for p, q in enumerate(rotation):
            P[q, p] = 1.0
        return P

    return SimpleNamespace(NAME='toy', LABELLING=seams, basis=lambda car=None: [('port', p) for p in range(12)],
                           generator=lambda car=None: H if car is None or car.cells == 1 else
                           (_ for _ in ()).throw(NotImplementedError('one cell')),
                           response=lambda car=None: H if response is None else response,
                           represent=represent, PARAMETERS=parameters or {}, cell=cell)


def laplacian():
    return carrier.cell().laplacian().toarray()


def test_the_cell_laplacian_passes_every_carrier_check():
    checks = ev.carrier_checks(toy(laplacian() / 2))
    assert {k: c['status'] for k, c in checks.items()} == {
        'native_cell': 'pass', 'hermitian': 'pass', 'locality': 'pass', 'rotations': 'pass',
        'rank_three_response': 'pass', 'federation': 'partial'}


def test_a_supplied_lattice_is_not_the_native_cell():
    square = [(i, j) for i in range(12) for j in (i + 1, i + 4) if j < 12 and (j != i + 1 or (i + 1) % 4)][:30]
    assert ev.carrier_checks(toy(np.zeros((12, 12)), seams=square))['native_cell']['status'] == 'fail'


def test_a_coupling_between_distant_ports_breaks_locality():
    H = laplacian()
    a, b = next((a, b) for a in range(12) for b in range(12) if a < b and H[a, b] == 0)
    H[a, b] = H[b, a] = -1.0
    assert ev.carrier_checks(toy(H))['locality']['status'] == 'fail'


def test_a_preferred_port_breaks_the_rotations():
    H = laplacian()
    H[0, 0] += 0.5
    assert ev.carrier_checks(toy(H))['rotations']['status'] == 'fail'


def test_rotations_move_the_native_registers():
    cand = toy(laplacian())
    cand.represent = lambda rotation, car: np.eye(12)
    assert ev.carrier_checks(cand)['rotations']['status'] == 'fail'


@pytest.mark.parametrize('phase_on_all_registers', [True, False])
def test_rotation_products_allow_common_phases_and_reject_relative_ones(phase_on_all_registers):
    from scipy.linalg import block_diag
    from model.executable_model import rotations

    labels = [('port', p) for p in range(12)] + [('seam', edge) for edge in CELL_SEAMS]
    positions = {label: i for i, label in enumerate(labels)}
    involution = next(g for g in rotations() if g != tuple(range(12)) and all(g[g[p]] == p for p in range(12)))
    candidate = toy(block_diag(laplacian(), 24 * np.eye(30)))
    candidate.basis = lambda car: labels

    def represent(rotation, car):
        targets = [positions[ev.register_at(label, rotation.__getitem__)] for label in labels]
        matrix = np.eye(len(labels), dtype=complex)[:, targets]
        if tuple(rotation) == involution:
            matrix[:, 0 if phase_on_all_registers else 12:] *= 1j
        return matrix

    candidate.represent = represent
    result = ev.carrier_checks(candidate)['rotations']
    assert result['status'] == ('pass' if phase_on_all_registers else 'fail')
    if not phase_on_all_registers:
        assert 'relative register phases' in result['detail']


def two_species(first, second, phased=()):
    """Port registers of two species on the cell. One half-turn carries the phase i on the listed positions."""
    from scipy.linalg import block_diag
    from model.executable_model import rotations

    labels = [('port', p, species) for species in (0, 1) for p in range(12)]
    positions = {label: i for i, label in enumerate(labels)}
    involution = next(g for g in rotations() if g != tuple(range(12)) and all(g[g[p]] == p for p in range(12)))
    candidate = toy(block_diag(first, second))
    candidate.basis = lambda car=None: labels

    def represent(rotation, car=None):
        targets = [positions[ev.register_at(label, rotation.__getitem__)] for label in labels]
        matrix = np.eye(len(labels), dtype=complex)[:, targets]
        if tuple(rotation) == involution:
            matrix[:, list(phased)] *= 1j
        return matrix

    candidate.represent = represent
    return candidate


def test_a_species_index_distinguishes_registers_at_one_port():
    half = laplacian() / 2
    candidate = two_species(half, half + 10 * np.eye(12))
    assert {k: c['status'] for k, c in ev.carrier_checks(candidate).items()} == {
        'native_cell': 'pass', 'hermitian': 'pass', 'locality': 'pass', 'rotations': 'pass',
        'rank_three_response': 'pass', 'federation': 'partial'}
    assert ev.register_at(('port', 3, 1), {3: 7}.__getitem__) == ('port', 7, 1)
    assert ev.register_at(('seam', (4, 2), 1), int) == ('seam', (2, 4), 1)
    assert ev.register_at(('port', 3), int) == ('port', 3)
    for labels in ([('port', p) for _ in (0, 1) for p in range(12)],
                   [('port', p, species, 0) for species in (0, 1) for p in range(12)],
                   [('port', p, species) for species in ('a', 'b') for p in range(12)]):
        candidate.basis = lambda car=None, labels=labels: labels
        assert ev.carrier_checks(candidate)['locality'] == {
            'status': 'fail', 'detail': 'the basis contains missing, duplicate or nonnative registers'}


@pytest.mark.parametrize(('phased', 'status'), [(range(12, 24), 'pass'), (range(18, 24), 'fail')])
def test_rotation_products_are_compared_within_each_species(phased, status):
    # One phase on a whole species enters no record. A phase on half of its registers does.
    candidate = two_species(laplacian(), 24 * np.eye(12), phased)
    result = ev.carrier_checks(candidate)['rotations']
    assert result['status'] == status
    if status == 'fail':
        assert 'relative register phases' in result['detail']


def test_nonzero_roundoff_is_reported_as_a_bound():
    # Exact zeros keep their digits. The last digits of roundoff differ between platforms.
    assert [ev.roundoff(x) for x in (0.0, 9.1e-16, 1e-12, 3.2e-7, float('inf'))] == [
        '0.0e+00', 'below 1.0e-12', '1.0e-12', '3.2e-07', 'inf']
    assert ev.carrier_checks(toy(laplacian()))['rotations']['detail'].endswith('(largest defect 0.0e+00)')
    phase = np.exp(0.3j * np.arange(12))
    moved = phase[:, None] * laplacian() * phase.conj()
    turned = toy((moved + moved.conj().T) / 2)
    plain = turned.represent
    turned.represent = lambda rotation, car=None: plain(rotation) * phase[list(rotation)] * phase.conj()
    checks = ev.carrier_checks(turned)
    assert checks['hermitian'] == {'status': 'pass', 'detail': 'largest asymmetry 0.0e+00'}
    assert checks['rotations'] == {
        'status': 'pass', 'detail': 'commutes with the sixty rotations of the cell (largest defect below 1.0e-12)'}


def test_a_coupling_between_two_species_breaks_locality():
    half = laplacian() / 2
    candidate = two_species(half, half + 10 * np.eye(12))
    H = candidate.generator().copy()
    H[0, 12] = H[12, 0] = 0.25
    candidate.generator = lambda car=None: H
    assert ev.carrier_checks(candidate)['locality'] == {
        'status': 'fail', 'detail': '2 couplings between registers that share no seam'}


def test_complex_generators_use_the_adjoint_and_retain_imaginary_couplings():
    H = laplacian().astype(complex)
    a, b = next((a, b) for a in range(12) for b in range(a + 1, 12) if H[a, b] == 0)
    H[a, b], H[b, a] = 1j, -1j
    checks = ev.carrier_checks(toy(H, response=laplacian()))
    assert checks['hermitian']['status'] == 'pass'
    assert checks['locality']['status'] == 'fail'
    H[b, a] = 1j
    assert ev.carrier_checks(toy(H, response=laplacian()))['hermitian']['status'] == 'fail'


def test_federation_requires_the_native_basis_in_each_cell():
    cand = toy(laplacian())
    cand.generator = lambda car: laplacian()
    assert ev.carrier_checks(cand)['federation']['status'] == 'fail'


def test_an_isolated_owner_fails_the_live_carrier_command_and_candidate_evaluation(monkeypatch, capsys):
    from model.__main__ import main
    from model.executable_model.validation import require_three_gateways

    fed = carrier.federation(0)
    isolated = [(fed.n + a, fed.n + b) for a, b in CELL_SEAMS]
    board = carrier.Carrier('one isolated owner', fed.n + 12, fed.seams + isolated)
    monkeypatch.setattr(carrier, 'federation', lambda level: board)
    assert main(['carrier']) == 1
    assert 'owner 20 has 0 external ports' in capsys.readouterr().out
    check = ev.carrier_checks(toy(laplacian()))['federation']
    assert check['status'] == 'fail'
    assert 'owner 20 has 0 external ports' in check['detail']
    with pytest.raises(ValueError, match='owner 0 has 0 external ports'):
        require_three_gateways(carrier.cell())


def test_swapping_gateway_partners_preserves_counts_but_changes_the_labelled_federation(monkeypatch, capsys):
    from model.__main__ import main

    original = carrier.federation(0)
    (a, b), (c, d) = [seam for seam in original.external if seam[0] // 12 == 3][:2]
    changed = carrier.Carrier('crossed gateways', original.n,
                              [s for s in original.seams if s not in {(a, b), (c, d)}] + [(a, d), (c, b)])
    assert np.array_equal(original.degree, changed.degree)
    assert carrier.federation_checks(original) == carrier.federation_checks(changed)
    monkeypatch.setattr(carrier, 'federation', lambda level: changed)
    assert main(['carrier']) == 1
    assert 'labelled seams differ from registered level 0' in capsys.readouterr().out
    check = ev.carrier_checks(toy(laplacian()))['federation']
    assert check['status'] == 'fail' and 'labelled seams' in check['detail']


def test_federation_rejects_a_link_between_unjoined_cells():
    cand = toy(laplacian())
    cand.basis = lambda car: [('port', p) for p in range(car.n)]

    def generator(car):
        H = car.laplacian().tolil()
        if car.cells > 1:
            a, b = next((0, b) for b in range(12, car.n) if b not in car.neighbours[0])
            H[a, b] = H[b, a] = 1.0
        return H.tocsr()

    cand.generator = generator
    check = ev.carrier_checks(cand)['federation']
    assert check['status'] == 'fail'
    assert 'nonlocal couplings 2' in check['detail']


def test_the_slowest_response_must_have_rank_three():
    flat = np.diag([0.0] + [1.0] * 11)
    assert ev.carrier_checks(toy(flat))['rank_three_response']['status'] == 'fail'


def test_spatial_inverse_checks_the_entire_anonymous_calibration():
    from .patch_spatial_readout import infer, slow_projector, transitions

    labels = np.random.default_rng(22).permutation(12)
    lap = laplacian()[np.ix_(labels, labels)]
    observed = transitions(lap, 1 / 16)
    angle, inferred, projector, rank, _ = infer(observed)
    assert angle == pytest.approx(1 / 16)
    assert np.array_equal(inferred, lap) and rank == 3

    # Two fast modes can exchange weight without changing the mean edge reading,
    # the slow space, or either forecast on the independent held record.
    adjacency = np.diag(np.diag(lap)) - lap
    levels, modes = np.linalg.eigh(adjacency)
    u, v = modes[:, np.isclose(levels, -1)].T[:2]
    shift = np.outer(u, u) - np.outer(v, v)
    negative = shift < -1e-12
    perturbed = observed + shift * (.5 * np.min(observed[negative] / -shift[negative]))
    assert np.min(perturbed) > 0 and np.max(abs(perturbed - observed)) > 1e-9
    np.testing.assert_allclose(perturbed.sum(axis=0), 1, rtol=0, atol=1e-12)
    np.testing.assert_allclose(perturbed, perturbed.T, rtol=0, atol=1e-12)
    assert np.mean(perturbed[adjacency > 0] - observed[adjacency > 0]) == pytest.approx(0, abs=1e-15)
    np.testing.assert_allclose(slow_projector(perturbed)[0], projector, rtol=0, atol=1e-12)
    with pytest.raises(ValueError, match="does not reproduce the calibration"):
        infer(perturbed)


@pytest.mark.parametrize(('unit', 'origin'), [(1e-10, 0), (1, 1e12)])
def test_energy_units_and_origin_preserve_the_threefold_band(unit, origin):
    response = unit * laplacian() + origin * np.eye(12)
    assert ev.carrier_checks(toy(response))['rank_three_response']['status'] == 'pass'


def test_small_energy_units_preserve_nonlocal_couplings_and_response_mismatch():
    h = laplacian()
    a, b = next((0, b) for b in range(1, 12) if h[0, b] == 0)
    h[a, b] = h[b, a] = -1
    checks = ev.carrier_checks(toy(1e-15 * h, response=1e-15 * laplacian()))
    assert checks['locality']['status'] == 'fail'
    assert checks['rank_three_response']['status'] == 'fail'


def test_a_zero_generator_cannot_borrow_the_cell_laplacian_response():
    check = ev.carrier_checks(toy(np.zeros((12, 12)), response=laplacian()))['rank_three_response']
    assert check['status'] == 'fail'
    assert 'differs from the registered' in check['detail']


def test_scalar_response_is_reconstructed_from_the_registered_seam_wedge_couplings(monkeypatch):
    scalar = laws.load('scalar_channel')
    checks = ev.carrier_checks(scalar)
    assert checks['rank_three_response']['status'] == 'pass'
    assert checks['federation']['status'] == 'partial'
    generate = scalar.generator
    monkeypatch.setattr(scalar, 'generator', lambda car: 2 * generate(car))
    check = ev.carrier_checks(scalar)['rank_three_response']
    assert check['status'] == 'fail'
    assert 'seam-wedge Gram' in check['detail']


def test_a_nonhermitian_response_cannot_pass_via_its_lower_triangle():
    response = laplacian().astype(complex)
    response[0, 1] += 1j
    assert ev.carrier_checks(toy(laplacian(), response=response))['rank_three_response']['status'] == 'fail'


@pytest.mark.parametrize('quantity', ['electron particle mass', 'spatial dimension', 'spacetime metric'])
def test_parameters_may_not_hardcode_an_observed_outcome(quantity):
    cand = toy(laplacian(), parameters={'x': {'value': 3, 'provenance': 'designed', 'quantity': quantity}})
    assert ev.parameter_check(cand)['status'] == 'fail'


def test_a_calibrated_parameter_names_its_observation():
    cand = toy(laplacian(), parameters={'x': {'value': 1, 'provenance': 'calibrated', 'quantity': 'service rate'}})
    assert ev.parameter_check(cand)['status'] == 'fail'
    cand.PARAMETERS['x']['observation'] = 'a declared clock comparison'
    assert ev.parameter_check(cand)['status'] == 'pass'


def test_every_candidate_declares_known_premises_and_runs_on_the_cell():
    for name in laws.names():
        result = ev.evaluate(name)
        assert result['checks']['native_cell']['status'] == 'pass'
        assert result['checks']['parameters']['status'] == 'pass'
        assert len(result['premises']) == len(ev.premise_register())


def test_written_evaluations_are_current():
    order = sorted(laws.names(), key=lambda n: (laws.load(n).ROLE != 'main', n))
    stale = [p for p, text in ev.outputs([ev.evaluate(n) for n in order]).items()
             if not p.exists() or p.read_text(encoding='utf-8') != text]
    assert not stale, f'run python -m model evaluate --write: {stale}'


def test_every_existing_law_has_an_explicit_assessment_for_each_required_id():
    from . import assessment

    ids = set()
    for filename in assessment.FILES:
        for group in assessment.read_json(assessment.HERE / filename)['groups']:
            for row in group['criteria']:
                assert set(assessment.SHORT) <= set(row['results']), row['id']
                assert row['id'] not in ids
                ids.add(row['id'])
    assert {'A1', 'A2', 'A3', 'FT-BAND', 'FT-CONFLUENCE'} <= ids
    gravity = next(group for group in assessment.definitions() if group['id'] == 'einstein')
    assert [row['id'] for row in gravity['criteria']] == [f'G{i}' for i in range(1, 7)]
    assert not {key.upper() for key in ids} & set(ev.report.COVERED)
    assert set(ev.report.COVERED.values()) <= ids
    ow = assessment.read_json(assessment.HERE / 'openwave_criteria.json')['groups'][0]['criteria']
    assert [(row['id'], row['upstream_number']) for row in ow] == [(f'OW-{i:02}', i) for i in range(1, 32)]

    for name in laws.names():
        particles = assessment.species_group(laws.load(name))['criteria']
        assert len(particles) == len({r['id'] for r in particles}) == 17


def test_every_row_says_in_one_short_sentence_why_oph_needs_it():
    reasons = {**ev.report.WHY, **ev.JOINT_WHY}
    assert set(ev.report.WHY) == set(ev.report.CHECKS) and set(ev.JOINT_WHY) == set(ev.JOINT)
    for group in ev.assessment.definitions():
        if group['id'] != 'openwave':  # an external benchmark, printed with its own purpose
            reasons.update({row['id']: row['why'] for row in group['criteria']})
    assert all(text.endswith('.') and 3 < len(text.split()) <= 12 for text in reasons.values()), reasons
    assert len(set(reasons.values())) == len(reasons)
    card = (ev.INDEX.parent / 'reciprocal_seam_v5' / 'SCORECARD.md').read_text(encoding='utf-8')
    assert all(f'| {text} |' in card for text in reasons.values())


def test_identifiers_in_frozen_receipts_lead_to_the_row_that_covers_them():
    ledger = (ev.HERE / 'EVIDENCE.md').read_text(encoding='utf-8')
    for old, row in ev.report.COVERED.items():
        assert f'<a id="{old.lower()}"></a>{old} | [{row}](#{row.lower()})' in ledger
        assert f'\n### {row}\n' in ledger


def test_local_writes_cover_every_gateway_of_three_spheres():
    from model.executable_model import carrier

    check = ev.sphere_write_check(laws.load('reciprocal_seam_v5'), carrier)
    assert check['status'] == 'pass' and '30, 120 and 480 gateways' in check['detail']

    class Leaky:
        PORT_DIMENSION, LABELLING = 49, carrier.CELL_SEAMS

        @staticmethod
        def seam_kraus(edge, contrast):
            return (ev.np.eye(49) * 0.9,)

    assert ev.sphere_write_check(Leaky, carrier)['status'] == 'fail'


def test_collider_links_open_stored_experiments_on_assessed_rows(tmp_path, monkeypatch):
    monkeypatch.setattr(ev, 'INDEX', tmp_path / 'CANDIDATE.md')
    config = tmp_path / 'scalar_channel' / 'scorecard.json'
    config.parent.mkdir()
    result = {'candidate': 'scalar_channel', 'requirements': [{'criteria': [{'id': 'A1'}, {'id': 'A2'}]}], 'joint': {}}
    view = 'https://ldc.floatingpragma.ai/v5/spheres.html'
    config.write_text(ev.json.dumps({'assessed': ['A1'], 'collider': {'A1': view}}))
    assert ev.scorecard_scopes([result]) == {'scalar_channel': {'A1'}}
    assert ev.report.collider(result, 'A1') == f' · [Collider]({view})' and ev.report.collider(result, 'A2') == ''
    for bad in ({'A2': view}, {'A1': 'https://example.org/x'}, {'A1': 'http://ldc.floatingpragma.ai/v5/'}, [view]):
        config.write_text(ev.json.dumps({'assessed': ['A1'], 'collider': bad}))
        with pytest.raises(SystemExit, match='Collider link'):
            ev.scorecard_scopes([result])


def test_mamenas_visser_package_and_historical_id_recover_the_same_evidence():
    result = ev.evaluate('mamenas_visser')
    assert result == ev.evaluate('n4_register')
    assert result['measurement']['value'] == 67509 / 200000
    row = ev.criterion(result, 'OW-04')
    assert row['status'] == 'demonstrated'
    assert row['demonstrated_measurement']['source'] in row['evidence']
    assert 'model/candidate_laws/mamenas_visser/openwave/row_04/independent_release/README.md' in row['evidence']
    assert row['full_credit']['source'].endswith('row_04/independent_release/records.json')
    assert 'model/candidate_laws/mamenas_visser/openwave/row_04/uniform_release/README.md' in row['evidence']
    assert 'model/candidate_laws/mamenas_visser/openwave/row_04/results.json' in row['evidence']
    for key in ('OW-02', 'OW-03', 'OW-08'):
        case = ev.criterion(result, key)
        assert case['status'] == 'partial'
        assert case['demonstrated_measurement']['source'] in case['evidence']
    pair = ev.criterion(result, 'OW-08')
    assert pair['demonstrated_measurement']['source'].endswith('row_08/fixed_receiver/README.md')
    assert 'preloaded energy' in pair['note']


def test_readout_matches_the_original_measurement_and_scope_is_preserved():
    result = ev.evaluate('interval_echo')
    rows = {r['id']: r for group in result['requirements'] for r in group['criteria']}
    m = result['measurement']
    original = ev.json.loads((ev.ROOT / m['source']).read_text())
    measured = original['cohorts']['panels']['alternating_2_6']['three_bits']
    assert (m['value'], m['standard_error']) == (measured['ratio'], measured['standard_error'])
    assert rows['OBS-01']['status'] == 'partial'
    assert 'Gate windows and movement are supplied.' in rows['OBS-01']['note']
    assert rows['SM-e']['status'] == 'open'
    assert ev.criterion(result, 'JOINT-relativistic-matter')['status'] == 'fails'
    assert ev.criterion(result, 'pr-43')['status'] == 'fulfilled'
    assert ev.criterion(result, 'unregistered') is None


def test_openwave_tally_only_counts_assessed_openwave_rows():
    result = {'requirements': [
        {'id': 'sm-inventory', 'criteria': [{'id': 'SM-X', 'status': 'demonstrated'}]},
        {'id': 'openwave', 'criteria': [
            {'id': 'OW-01', 'status': 'partial'}, {'id': 'OW-02', 'status': 'open'},
        ]},
    ]}
    assert ev.report.openwave_tally(result) == '0 D · 1 P · 1 O · 0 C'
    assert ev.report.openwave_tally(result, {'SM-X', 'OW-01'}) == '0 D · 1 P · 0 O · 0 C (1 of 2 assessed)'
    assert ev.report.openwave_tally(result, {'SM-X'}) == '0 of 2 assessed'


def test_reciprocal_seam_scorecard_retains_evidence_and_submission_hold():
    result = ev.evaluate('reciprocal_seam')
    directory = ev.INDEX.parent / 'reciprocal_seam'
    rendered = ev.report.scorecard([result], directory)
    stability = ev.criterion(result, 'OW-04')
    assert stability['status'] == 'demonstrated'
    assert stability['full_credit']['source'].endswith('row_04/quantum_flight/readings.json')
    assert 'radiation packet' in stability['full_credit']['scope']
    assert stability['row_review']['expected_mark'] == '⚠️'
    assert 'material particle remains open' in stability['row_review']['limit']
    assert any(path.endswith('row_04/quiet-selector.json') for path in stability['evidence'])
    assert stability['filing']['resubmission'] == 'HOLD'
    assert 'Interval Echo pin' in stability['filing']['official_status']
    for key in ('OW-02', 'OW-26', 'OW-27', 'OW-28'):
        case = ev.criterion(result, key)
        line = next(s for s in rendered.splitlines() if s.startswith(f'| [{key}]'))
        assert case['status'] == ('partial' if key in ('OW-26', 'OW-27') else 'open') and case['note'] in line
        assert all(ev.report.local_link(s, directory) in line for s in case['evidence'])
    for number in range(1, 32):
        key = f'OW-{number:02}'
        case = ev.criterion(result, key)
        review = case['row_review']
        line = next(s for s in rendered.splitlines() if s.startswith(f'| [{key}]'))
        assert f"**{case['status'].capitalize()}**" in line
        assert review['reading'] in line and review['limit'] in line
        assert f"Expected {review['expected_mark']}" in line
        assert ev.report.local_link(review['source'], directory) in line
    gravity = ev.criterion(result, 'OW-26')['row_review']
    prior_gravity = ev.criterion(result, 'OW-26')['note']
    assert 'four-stock' in prior_gravity and 'injected force' in prior_gravity
    assert '3.1%' in prior_gravity and 'proper volume' in prior_gravity
    assert '3.425%' in prior_gravity and 'rim' in prior_gravity
    assert 'Three disk groups' in prior_gravity
    assert 'nine inward releases' in prior_gravity
    assert '3.496-fold' in gravity['reading'] and 'unfitted' in gravity['reading']
    assert '15 settings' in prior_gravity and '0.0014%' in prior_gravity
    assert '15-pair' in prior_gravity and 'order 39' in prior_gravity
    assert '2.62%' in ev.criterion(result, 'OW-26')['note']
    assert '61 faces' in ev.criterion(result, 'OW-26')['note']
    assert 'derive g without fitting' in gravity['limit'].lower()
    assert gravity['source'].endswith('gateway/active/flower/NOTE.md')
    assert '33 placements' in prior_gravity and 'matched mean' in prior_gravity
    historical = ev.criterion(result, 'OW-26')
    assert all(key in historical['note'] for key in ('inverse distance squared', '8.47', 'charge kick', 'neutral packet'))
    assert any(str(path).endswith('cold/routes/NOTE.md') for path in historical['evidence'])
    assert any(str(path).endswith('region/disk/wider.json') for path in historical['evidence'])
    assert 'same work and recoil inertia' in historical['note']
    assert any(str(source).endswith('clock_pair/shield/NOTE.md') for source in historical['evidence'])
    assert any(str(source).endswith('cold/source/NOTE.md') for source in historical['evidence'])
    assert 'sixteen-stock' in historical['note']
    assert any(str(path).endswith('cold/region/NOTE.md') for path in historical['evidence'])
    assert '28' in historical['note'] and 'inverse-square' in historical['note']
    assert 'same work and translation inertia' in historical['note']
    assert any(str(source).endswith('retarded/groups/NOTE.md') for source in historical['evidence'])
    clock = ev.criterion(result, 'OW-27')
    assert '1,232' in clock['note']
    assert 'fresh pairs' in clock['note']
    assert '60°' in clock['note'] and 'marked pulse' in clock['note']
    assert clock['row_review']['source'].endswith('row_27/catalogue_link/NOTE.md')
    assert 'launch age' in clock['note']
    assert '203' in clock['note'] and 'stationary delay' in clock['note']
    assert 'four counts' in clock['note']
    assert 'supplied metric' in clock['note']
    assert 'clock rate undetermined' in clock['note']
    assert 'receiving hand' in clock['note']
    assert 'Level 202 receiver' in clock['row_review']['reading']
    assert '180°' in clock['note'] and 'exterior observations' in clock['note'].lower()
    assert '88 and 56' in clock['note']
    assert any(str(path).endswith('dispersion/hands.json') for path in clock['evidence'])
    assert any(str(path).endswith('medium/autonomous/flight/NOTE.md') for path in clock['evidence'])
    assert 'persistent cold receivers' in clock['note']
    assert any(str(path).endswith('medium/dynamic/pilot/NOTE.md') for path in clock['evidence'])
    assert any(str(path).endswith('cold/ticks/NOTE.md') for path in clock['evidence'])
    assert 'programmed medium' in clock['note'] and 'scattering' in clock['row_review']['limit']
    assert clock['row_review']['expected_mark'] == '🚧'
    assert gravity['expected_mark'] == '🚧'
    assert 'galactic' in ev.criterion(result, 'OW-19')['note']
    assert 'HOLD for submission' in ev.criterion(result, 'OW-28')['note']
    for switch in ('yes', True):
        with pytest.raises(ValueError, match='showing the assessment'):
            ev.assessment.validate_support('OW-02', {'evidence': [], 'show_evidence_on_scorecard': switch}, {}, {})


def test_openwave_packages_match_the_reviewed_credit_forecasts():
    directory = ev.ROOT / 'openwave'
    index = (directory / 'README.md').read_text(encoding='utf-8')
    eligible = {}
    for law, suffix in [('reciprocal_seam', ''), ('reciprocal_seam_v4', '/v4'),
                        ('reciprocal_seam_v5', '/v5')]:
        result = ev.evaluate(law)
        for number in range(1, 32):
            row = ev.criterion(result, f'OW-{number:02}')
            # Candidates can have different coverage. Never infer a forecast for an unreviewed row.
            if suffix and 'row_review' not in row:
                assert row['status'] == 'open' and not row['evidence']
                continue
            mark = row['row_review']['expected_mark']
            if row['status'] in {'partial', 'demonstrated'} and mark in {'⚠️', '✅'}:
                eligible[f'{number}{suffix}'] = mark

    assert {p.parent.relative_to(directory).as_posix() for p in directory.rglob('PR.md')} == set(eligible)
    numbers = {key.split('/')[0] for key in eligible}
    assert {p.name for p in directory.iterdir() if p.is_dir() and p.name.isdecimal()} == numbers
    for number, mark in eligible.items():
        assert f']({number}/PR.md)' in index
        header = (directory / number / 'PR.md').read_text(encoding='utf-8').split('\n\n')[1]
        assert mark in header
        if mark == '⚠️':
            assert 'HOLD' in header


def test_off_axis_clock_receipt_is_attributed_to_the_published_record_dust():
    receipt = 'model/candidate_laws/interval_echo/openwave/row_27_metric/dust_exterior/dust-clocks.json'
    for candidate in ('reciprocal_seam', 'interval_echo', 'interval_echo_published_records'):
        evidence = ev.criterion(ev.evaluate(candidate), 'OW-27')['evidence']
        assert (receipt in evidence) == (candidate == 'interval_echo_published_records')


def test_v5_scorecard_identifies_the_observers_world_before_any_grade():
    directory = ev.INDEX.parent / 'reciprocal_seam_v5'
    result = ev.evaluate('reciprocal_seam_v5')
    rendered = ev.report.scorecard([result], directory, scopes=ev.scorecard_scopes([result]))
    intro = rendered.split('## Common carrier', 1)[0]
    assert '3+1D field' in intro and 'settled sphere' in intro
    assert '(openwave/world/README.md)' in intro and '/v5/?mode=world' in intro
    assert 'archived histories' in intro and 'fresh experiments' in intro
    assert 'Each clock' in intro and 'Shared spacetime' in intro


def test_v5_openwave_assessments_stay_brief_and_link_to_the_record():
    directory = ev.INDEX.parent / 'reciprocal_seam_v5'
    result = ev.evaluate('reciprocal_seam_v5')
    rendered = ev.report.scorecard([result], directory, scopes=ev.scorecard_scopes([result]))
    rows = [line for line in rendered.splitlines() if line.startswith('| [OW-')]
    assert len(rows) == 31
    for line in rows:
        key = line.split(']')[0].split('[')[1]
        case = ev.criterion(result, key)
        review = case['row_review']
        short = f"{review['reading']} {review['limit']}"
        assert short in line and len(short.split()) <= 20, key
        assert '<details>' not in line
        assert f"[Evidence]({ev.report.local_link(review['source'], directory)})" in line
        if experiment := review.get('ldc_experiment'):
            assert experiment['url'].startswith('https://ldc.floatingpragma.ai/v5/')
            assert f"[{experiment['label']}]({experiment['url']})" in line
        if key in {'OW-02', 'OW-11', 'OW-30'}:
            assert 'particles-leptons.html#guide-gap' in line


def test_v4_scorecard_keeps_brief_assessments_and_links_to_detailed_evidence():
    directory = ev.INDEX.parent / 'reciprocal_seam_v4'
    result = ev.evaluate('reciprocal_seam_v4')
    scopes = ev.scorecard_scopes([result])
    reviewed = scopes[result['candidate']]
    criteria = {r['id'] for group in result['requirements'] for r in group['criteria']}
    assert reviewed == set(ev.report.CHECKS) | criteria | {'joint-' + key for key in result['joint']}
    rendered = ev.report.scorecard([result], directory, scopes=scopes)
    assert 'Unmeasured' not in rendered
    assert f'All {len(reviewed)} criteria assessed.' in rendered
    assert 'Blank cells await' not in rendered
    forecasts = [case['row_review']['expected_mark'] for group in result['requirements']
                 if group['id'] == 'openwave' for case in group['criteria']]
    assert len(forecasts) == 31
    for mark, name in (('✅', 'full'), ('⚠️', 'partial'), ('🚧', 'uncredited')):
        assert f'{forecasts.count(mark)} {name} ({mark})' in rendered
    partial = ev.report.scorecard([result], directory, scopes={result['candidate']: reviewed - {'OW-26'}})
    assert 'Blank cells await' in partial and 'Local forecast for OpenWave' not in partial
    ledger = ev.report.evidence_ledger([result])
    for key in reviewed:
        if key in ev.report.CHECKS:
            case = result['checks'][key]
            line = next(s for s in rendered.splitlines() if s.startswith(f'| {ev.report.CHECKS[key]} |'))
            assert case['scorecard_summary'] in line and len(case['scorecard_summary'].split()) <= 32
            assert f"[Evidence]({ev.report.local_link(case['source'], directory)})" in line
            assert ev.report.GRADES[case['status']] in line
            continue
        if key.startswith('joint-'):
            case = result['joint'][key.removeprefix('joint-')]
            line = next(s for s in rendered.splitlines() if f'#{key})' in s)
            assert line.endswith(f"| {ev.report.GRADES[case['status']]} |")
            assert case['note'] and case['note'] in ledger and case['evidence']
            continue
        case = ev.criterion(result, key)
        line = next(s for s in rendered.splitlines() if s.startswith(f'| [{key}]'))
        cell = line.split('|', 2)[2].removesuffix(' |')
        if review := case.get('row_review'):
            summary = f"{review['reading']} {review['limit']}"
            source = review['source']
            assert f"Expected {review['expected_mark']}" in cell
        else:
            summary = case['scorecard_summary']
            source = case['evidence'][0]
        assert summary in cell and len(summary.split()) <= 32, key
        assert f"[Evidence]({ev.report.local_link(source, directory)})" in cell
        assert case['note'] in ledger and case['note'] not in cell


def test_every_scorecard_requirement_links_to_its_own_evidence_heading():

    ledger = ev.HERE / 'EVIDENCE.md'
    evidence = ledger.read_text()
    headings = {title.casefold() for title in re.findall(r'^### (.+)$', evidence, re.M)}
    cards = [ev.SCORECARD, *(ev.INDEX.parent / law / 'SCORECARD.md' for law in laws.names())]
    expected = None
    for path in cards:
        links = re.findall(r'\]\(([^()]*EVIDENCE\.md)#([^)]*)\)', path.read_text())
        assert all((path.parent / target).resolve() == ledger for target, _ in links), path
        targets = {anchor for _, anchor in links}
        assert {'ow-31', 'sm-h', 'joint-one-law'} <= targets
        assert targets - {'full-premise-register'} <= headings
        if expected is None:
            expected = targets
        assert targets == expected, path


def test_template_is_blank_and_the_mamenas_visser_card_only_grades_its_studies():
    def grades(path):
        rows = (line for line in path.read_text().splitlines()
                if line.startswith('| ') and not line.startswith(('| ---', '| What is checked',
                                                                   '| Requirement |', '| Joint requirement |')))
        return {line.split('|', 2)[1].strip(): line.rsplit('|', 2)[1].strip() for line in rows}

    folder = ev.INDEX.parent
    template = grades(ev.SCORECARD)
    assert template and set(template.values()) == {''}
    card = folder / 'mamenas_visser' / 'SCORECARD.md'
    assessed = set()
    for title, grade in grades(card).items():
        if grade:
            joint = re.search(r'EVIDENCE\.md#(joint-[\w-]+)\)', title)
            assessed.add(joint.group(1) if joint else title.split(']')[0].lstrip('['))
    configured = set(ev.json.loads(card.with_name('scorecard.json').read_bytes())['assessed'])
    assert assessed == configured
    assert {f'OW-{i:02}' for i in range(1, 32)} <= assessed
    assert any('**Demonstrated**' in grade for title, grade in grades(card).items()
               if title.startswith('[PATCH-01]'))
    assert '**Counterexample**' in next(grade for title, grade in grades(card).items()
                                       if title.startswith('[FT-CURRENT]'))
    assert ' of 31.' in card.read_text()
    assert any('**Partial**' in grade for grade in grades(folder / 'interval_echo' / 'SCORECARD.md').values())


def test_law_local_evidence_rejects_unknown_rows_or_duplicate_attribution(tmp_path, monkeypatch):
    from . import assessment

    monkeypatch.setattr(assessment, 'ROOT', tmp_path)
    monkeypatch.setattr(assessment, 'HERE', tmp_path)
    monkeypatch.setattr(assessment, 'FILES', ['criteria.json'])
    local = tmp_path / 'local.json'
    case = {'status': 'open', 'note': 'Held outcome.', 'evidence': []}
    catalogue = {'groups': [{'criteria': [{'id': 'OW-03', 'results': {}}]}],
                 'candidate_results': {'n4_register': 'local.json'}}
    (tmp_path / 'criteria.json').write_text(ev.json.dumps(catalogue))
    local.write_text(ev.json.dumps({'OW-03': case}))
    assert assessment.definitions()[0]['criteria'][0]['results'] == {'n4_register': case}
    local.write_text(ev.json.dumps({'OW-00': case}))
    with pytest.raises(ValueError, match='unknown or duplicate'):
        assessment.definitions()
    catalogue['groups'][0]['criteria'][0]['results']['n4_register'] = case
    (tmp_path / 'criteria.json').write_text(ev.json.dumps(catalogue))
    local.write_text(ev.json.dumps({'OW-03': case}))
    with pytest.raises(ValueError, match='unknown or duplicate'):
        assessment.definitions()


def test_scorecard_configuration_distinguishes_blank_unrestricted_and_invalid_rows(tmp_path, monkeypatch):
    monkeypatch.setattr(ev, 'INDEX', tmp_path / 'CANDIDATE.md')
    config = tmp_path / 'mamenas_visser' / 'scorecard.json'
    config.parent.mkdir()
    result = {'candidate': 'n4_register', 'requirements': [{'criteria': [{'id': 'OW-02'}]}], 'joint': {}}
    assert ev.scorecard_scopes([result]) == {}
    for setting, expected in [({'blank': True}, {'n4_register': set()}), ({'blank': False}, {}),
                              ({'assessed': ['OW-02']}, {'n4_register': {'OW-02'}})]:
        config.write_text(ev.json.dumps(setting))
        assert ev.scorecard_scopes([result]) == expected
    for bad in [{'assessed': ['OW-00']}, {'assessed': ['OW-02', 'OW-02']}, {'blank': 1}, {'assessed': [None]}]:
        config.write_text(ev.json.dumps(bad))
        with pytest.raises(SystemExit):
            ev.scorecard_scopes([result])


def test_openwave_rows_distinguish_free_stability_from_electron_identity_and_driven_waves_from_free_waves():
    result = ev.evaluate('interval_echo')
    scorecard = ev.report.scorecard([result])
    ledger = ev.report.evidence_ledger([result])
    for key in ('OW-04', 'OW-09', 'OW-19', 'OW-30'):
        row = ev.criterion(result, key)
        measurement = row['demonstrated_measurement']
        assert measurement['source'] in row['evidence']
        link = f"[{measurement['label']}]({ev.report.local_link(measurement['source'])})"
        assert measurement['kind'] == 'mixed'
        expected_grade = 'partial' if key in ('OW-09', 'OW-30') else 'demonstrated'
        assert row['status'] == expected_grade
        assert ev.criterion(result, 'SM-e')['status'] == 'open'
        if key == 'OW-09':
            assert measurement['source'].endswith('guard_echo/short/README.md')
            assert any(path.endswith('critical_emission/charge_current/compact.py') for path in row['evidence'])
            assert any(path.endswith('passive_signed_release/results.json') for path in row['evidence'])
        if key == 'OW-30':
            assert measurement['source'].endswith('row_30_native_wall/clocked_guard/README.md')
            assert any(path.endswith('clocked_guard/prism_counts.npz') for path in row['evidence'])
            assert any(path.endswith('clocked_guard/REFINEMENT.md') for path in row['evidence'])
            assert any(path.endswith('submission/row_30_confirmation/README.md') for path in row['evidence'])
            assert any(path.endswith('row_30_collective/sharp_growth/README.md') for path in row['evidence'])
            assert any(path.endswith('row_30_cautions/README.md') for path in row['evidence'])
            assert any(path.endswith('polar_recoil/counts.json') for path in row['evidence'])
        if key == 'OW-19':
            assert measurement['source'].endswith('neutral_guide/polar_ring/README.md')
            assert any(path.endswith('polar_ring/Charge.lean') for path in row['evidence'])
        filing = row['filing']
        assert filing['decision'] in row['sources'] and filing['review'] in row['evidence']
        expected_official = '⚠️ Partial' if key == 'OW-04' else '🚧 Not yet tested'
        assert filing['official_status'] == expected_official
        grade = (f"**{expected_grade.title()}**. Records on supplied settings · {link}. "
                 f"OpenWave · [{expected_official}]({filing['decision']}). "
                 f"{filing.get('stage_label', 'Resubmission')} · [HOLD]({ev.report.local_link(filing['review'])})")
        scorecard_row = next(line for line in scorecard.splitlines() if line.startswith(f'| [{key}]'))
        assert grade in scorecard_row
        assert grade in ledger.split(f'### {key}\n', 1)[1].split('\n### ', 1)[0]


def test_written_field_comparison_is_scoped_to_the_separate_generator():
    result = ev.evaluate('interval_echo')
    rows = next(group['criteria'] for group in result['requirements'] if group['id'] == 'openwave')
    electron = ev.criterion(result, 'SM-e')
    assert electron['status'] == 'open'
    study = electron['comparison']
    assert study['law'] == 'Written-field Laplacian extension'
    assert 'Screened flux in a separate signed-load construction' in ev.report.comparison_link(study)
    assert study['source'] not in electron['evidence']
    assert study['source'].endswith('interval_echo/openwave/electron_field/README.md')
    for row in rows:
        if 'comparison' in row:
            assert row['comparison']['source'] not in row['evidence']
            assert ev.report.criterion_grade(row) == ev.report.criterion_grade(
                {key: value for key, value in row.items() if key != 'comparison'}
            )
    assert all('comparison' not in row for row in ev.assessment.species_group(laws.load('scalar_channel'))['criteria'])
    ledger = ev.report.evidence_ledger([result])
    electron_entry = ledger.split('### SM-e\n', 1)[1].split('\n### ', 1)[0]
    assert study['finding'] in electron_entry
    assert ev.report.local_link(study['source']) in electron_entry
    assert ev.report.comparison_link(study) in ev.report.scorecard([result])

    contact, = electron['additional_comparisons']
    assert contact['law'] == 'Periodic repulsive Weyl contact ring'
    assert contact['source'] not in electron['evidence']
    assert contact['finding'] in electron_entry
    assert ev.report.comparison_link(contact) in ev.report.scorecard([result])


def test_pinned_dark_contact_control_uses_all_native_load_columns():
    from model.candidate_laws.interval_echo.openwave.electron_field import dark_contact

    dark_contact.run()


def test_photon_comparisons_keep_each_construction_and_evidence_visible():
    result = ev.evaluate('interval_echo')
    photon = ev.criterion(result, 'SM-photon')
    studies = ev.assessment.comparison_studies(photon)
    assert photon['status'] == 'open'
    assert len(studies) == len({s['law'] for s in studies}) == 2
    scorecard = ev.report.scorecard([result])
    evidence = ev.report.evidence_ledger([result])
    for study in studies:
        assert ev.report.comparison_link(study) in scorecard
        assert study['finding'] in evidence
        assert study['source'] not in photon['evidence']


@pytest.mark.parametrize("kind", ["derivable", "calibration"])
def test_candidate_assessment_is_reported_independently_of_programme_register(tmp_path, monkeypatch, kind):
    directory = tmp_path / "model" / "candidate_laws" / "interval_echo"
    directory.mkdir(parents=True)
    (directory / "readings.json").write_text("{}")
    candidate = SimpleNamespace(NAME="interval_echo", PREMISES={
        "PR-1": {"status": "fulfilled", "evidence": ["readings.json"],
                 "note": "Two counters recover the prescribed finite ratio."}
    })
    premise = {"id": "PR-1", "name": "physical reading", "statement": "The physical reading is calibrated.",
               "premise_kind": kind, "status": "Open"}
    roles = {"types": {}, "overrides": {"PR-1": {"role": "designer"}},
             "defaults": {kind: "law"}}
    monkeypatch.setattr(ev, "ROOT", tmp_path)
    result, = ev.premise_rows(candidate, [premise], roles)
    assert result["role"] == "designer"
    assert result["status"] == "fulfilled"
    assert "prescribed finite ratio" in result["note"]


def test_measured_premises_preserve_the_candidate_and_reject_duplicate_sources(tmp_path, monkeypatch):
    import json

    directory = tmp_path / 'model' / 'candidate_laws' / 'test_source'
    directory.mkdir(parents=True)
    (directory / 'receipt.json').write_text('{}')
    path = directory / 'premise_results.json'
    path.write_text(json.dumps({'PR-1': {'status': 'fulfilled', 'evidence': ['receipt.json'],
                                        'note': 'Finite run with a complete public record.'}}))
    candidate = SimpleNamespace(NAME='test_source', PREMISES={})
    premise = {'id': 'PR-1', 'name': 'record', 'statement': 'A record is emitted.',
               'premise_kind': 'derivable'}
    roles = {'types': {}, 'overrides': {}, 'defaults': {'derivable': 'law'}}
    monkeypatch.setattr(ev, 'ROOT', tmp_path)
    assert ev.premise_rows(candidate, [premise], roles)[0]['status'] == 'fulfilled'
    assert candidate.PREMISES == {}
    candidate.PREMISES['PR-1'] = {'status': 'open'}
    with pytest.raises(SystemExit, match='duplicate premise assessments'):
        ev.premise_rows(candidate, [premise], roles)

    # A new observation may supersede exactly the historical assessment it names.
    from hashlib import sha256
    old = {'status': 'partial', 'evidence': ['first.json'], 'note': 'First source only.'}
    (directory / 'first.json').write_text('{}')
    candidate.PREMISES['PR-1'] = old
    measured = json.loads(path.read_text())
    measured['PR-1']['supersedes_sha256'] = sha256(
        json.dumps(old, sort_keys=True, separators=(',', ':')).encode()
    ).hexdigest()
    path.write_text(json.dumps(measured))
    updated = ev.premise_rows(candidate, [premise], roles)[0]
    assert updated['status'] == 'fulfilled' and updated['evidence'] == ['first.json', 'receipt.json']
    assert updated['note'] == 'First source only. Finite run with a complete public record.'
    assert candidate.PREMISES['PR-1'] is old
    candidate.PREMISES['PR-1'] = dict(old, status='fails')
    with pytest.raises(SystemExit, match='prior premise assessment has changed'):
        ev.premise_rows(candidate, [premise], roles)
    del candidate.PREMISES['PR-1']
    with pytest.raises(SystemExit, match='no prior premise assessment'):
        ev.premise_rows(candidate, [premise], roles)


def test_explicit_full_credit_certificate_checks_its_stated_premises():
    from .assessment import validate_support

    source = 'model/evaluation/repair_band.json'
    row = {'premises': ['PR-11'], 'sources': ['https://example.org/definition']}
    record = {'status': 'demonstrated', 'evidence': [source], 'note': 'Finite family.'}
    validate_support('FT', record, row, {'PR-11': 'partial'})
    record['full_credit'] = {'kind': 'state', 'scope': 'Three slow eigenvectors of the cell.', 'source': source}
    with pytest.raises(ValueError, match='undischarged'):
        validate_support('FT', record, row, {'PR-11': 'partial'})
    validate_support('FT', record, row, {'PR-11': 'fulfilled'})
    record['evidence'].append('https://example.org/fabricated-study')
    with pytest.raises(ValueError, match='external evidence'):
        validate_support('FT', record, row, {'PR-11': 'fulfilled'})


def test_evidence_requires_repository_files_and_resolves_line_ranges(tmp_path, monkeypatch):
    from .assessment import check_source

    d = tmp_path / 'model' / 'candidate_laws' / 'toy'
    d.mkdir(parents=True)
    (d / 'one.txt').write_text('only line')
    monkeypatch.setattr(ev, 'ROOT', tmp_path)
    cand = SimpleNamespace(NAME='toy')
    ev.evidence_ok(cand, ['one.txt#L1'])
    for item in ('.', '../', '/tmp', '../../../../outside.txt', 'one.txt#L2', 'one.txt#L1-L0'):
        with pytest.raises(SystemExit):
            ev.evidence_ok(cand, [item])
    with pytest.raises(ValueError, match='Unknown repository'):
        check_source('https://invalid.example/research', root=tmp_path, local=True)


@pytest.mark.parametrize('name,quantity', [('electron_rest_energy', 'energy unit'), ('coefficient', 'electron rest mass')])
def test_parameter_screen_includes_the_name_and_species_energy(name, quantity):
    cand = toy(laplacian(), parameters={name: {'value': 1, 'quantity': quantity, 'provenance': 'designed'}})
    assert ev.parameter_check(cand)['status'] == 'fail'


def test_an_operator_calculation_cannot_discharge_a_physical_clock_row():
    source = 'model/evaluation/repair_band.json'
    row = {'sources': [], 'premises': []}
    witness = {'kind': 'state', 'scope': 'A calculator diagonalizes the supplied matrix.', 'source': source}
    record = {'status': 'demonstrated', 'evidence': [source], 'full_credit': witness}
    with pytest.raises(ValueError, match='needs observer records'):
        ev.assessment.validate_support('OBS-01', record, row, {})
    witness['kind'] = 'record'
    with pytest.raises(ValueError, match='identify the observer'):
        ev.assessment.validate_support('OBS-01', record, row, {})


def test_markdown_evidence_anchor_must_exist(tmp_path):
    path = tmp_path / 'note.md'
    path.write_text('# Note\n\n## Held acquisition\n')
    ev.assessment.check_source('note.md#held-acquisition', root=tmp_path)
    with pytest.raises(ValueError, match='Unknown Markdown evidence heading'):
        ev.assessment.check_source('note.md#result-never-acquired', root=tmp_path)


def test_one_law_full_grade_is_incompatible_with_an_open_law_premise():
    candidate = SimpleNamespace(NAME='interval_echo', JOINT={'one-law': {
        'status': 'fulfilled', 'note': 'Claimed discharge.', 'evidence': ['SPEC.md']}})
    with pytest.raises(SystemExit, match="undischarged law premises"):
        ev.joint_rows(candidate, [{'id': 'PR-01', 'role': 'law', 'status': 'partial'}])


def test_every_supplemental_result_leads_with_its_full_criterion_grade():
    from . import assessment, report

    seen = set()
    for group in assessment.definitions():
        for row in group['criteria']:
            for candidate, case in row['results'].items():
                if 'demonstrated_measurement' in case:
                    grade = report.criterion_grade(case)
                    assert grade.startswith(f"**{assessment.STATUS[case['status']]}**. "), (row['id'], candidate)
                    assert grade.count('**') == 2 and 'Demonstrated measurement' not in grade
                    seen.add(case['status'])
    assert {'open', 'partial'} <= seen
