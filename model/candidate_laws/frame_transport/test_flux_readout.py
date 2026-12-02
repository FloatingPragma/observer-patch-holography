import numpy as np
import pytest

from . import flux_completion, flux_readout as read, law


@pytest.mark.parametrize('species', law.FRAMED)
def test_port_reader_recovers_a_distinct_asymmetric_preparation_in_any_phase_gauge(species):
    source = np.ones(12)
    source[[0, 3, 5, 6]] += [0.25, -0.5, 0.75, -0.5]
    h = law.framed_cell_cost(species, source)
    probabilities = read.port_tables(h)
    gamma = np.exp(1j * np.arange(12) ** 2)
    other = gamma[:, None] * h * gamma.conj()[None, :] + 7 * np.eye(12)
    np.testing.assert_allclose(read.port_tables(other), probabilities, rtol=0, atol=1e-13)
    # Even all wait times on sharp ports cannot distinguish the antiunitary
    # sign alternative. The inverse uses its supplied hopping convention.
    np.testing.assert_allclose(read.port_tables(-h.conj()), probabilities, rtol=0, atol=1e-13)
    estimate = read.recover_source(species, read.reciprocal_coefficients(probabilities),
                                   float(read.cubic_error_bound()))
    np.testing.assert_allclose(estimate, source, rtol=0, atol=read.source_error_bound(species))


def test_inverse_rejects_impossible_records_even_though_pseudoinverses_exist():
    curl, faces = [np.asarray(x, float) for x in flux_completion.face_incidence()]
    # A pure vertex gradient on edges has zero curl and cannot be a nonzero
    # gradient between dual faces. Ignoring the residual would return all ones.
    fake = np.array([int(a == 0) - int(b == 0) for a, b in law.CELL_SEAMS])
    assert np.all(curl @ fake == 0)
    with pytest.raises(ValueError, match='integrate'):
        read.recover_source(law.A, fake)
    loads = np.full(20, 3.0)
    loads[:2] += [0.4, -0.4]
    assert np.max(abs(faces @ np.linalg.lstsq(faces, loads, rcond=None)[0] - loads)) > 0.05
    fake = curl.T @ np.sin(2 * np.pi * law.A.load * loads / 60) / 4
    with pytest.raises(ValueError, match='port source'):
        read.recover_source(law.A, fake)
    with pytest.raises(ValueError, match='complete'):
        read.reciprocal_coefficients(np.zeros((3, 12, 12)))
    with pytest.raises(ValueError, match='framed'):
        read.recover_source(law.REGISTERED, np.zeros(30))


@pytest.mark.parametrize('species', law.FRAMED)
def test_closed_branch_includes_both_extrema(species):
    source = np.ones(12)
    source[0], source[3] = 2.5, -0.5
    curl, faces = [np.asarray(x, float) for x in flux_completion.face_incidence()]
    assert (min(faces @ source), max(faces @ source)) == read.FACE_BRANCH
    cubic = curl.T @ np.sin(2 * np.pi * abs(species.load) * (faces @ source) / 60) / 4
    np.testing.assert_allclose(read.recover_source(species, cubic), source, atol=1e-12)
    tables = read.port_tables(law.framed_cell_cost(species, source))
    np.testing.assert_allclose(read.source_from_tables(species, tables), source,
                               atol=read.source_error_bound(species), rtol=0)
    outside = source.copy()
    outside[[0, 3]] += [0.05, -0.05]
    with pytest.raises(ValueError, match='incompatible with this inverse branch'):
        read.source_from_tables(species, read.port_tables(law.framed_cell_cost(species, outside)))


@pytest.mark.parametrize('species', law.FRAMED)
def test_complete_tables_reject_impossible_symmetric_data_which_all_reciprocal_reads_miss(species):
    for matrix in (np.eye(12), np.full((12, 12), 1 / 12)):
        tables = np.repeat(matrix[None, :, :], len(read.EXPOSURES), axis=0)
        np.testing.assert_allclose(read.recover_source(species, read.reciprocal_coefficients(tables)), 1)
        with pytest.raises(ValueError, match='forward consistency'):
            read.source_from_tables(species, tables)


def test_indistinguishable_hypotheses_cannot_claim_a_shot_budget():
    source = np.full(12, 12)
    tables = read.port_tables(law.framed_cell_cost(law.B))
    with pytest.raises(ArithmeticError, match='overlapping amplitude'):
        read._finite_shots(law.B, (source, source), (tables, tables))


def test_every_output_of_the_two_crossing_laws_is_distinguished_by_the_existing_reader():
    result = read.run()
    assert result['exposures'] == [1/8, 1/4, 3/8]
    assert result['coin_records']['0'] == result['coin_records']['1']
    for cell in result['coin_records']['0'].values():
        for item in cell.values():
            assert min(item['largest_total_variation_over_starts_by_exposure']) > 4e-5
            assert item['upper_bound_on_each_reconstructed_port_error'] < 0.016
            budget = item['iid_discrimination']
            n = budget['repetitions_per_start_and_exposure_for_one_percent_error']
            assert 0 < n < 32000 and budget['total_independent_trials'] == 36 * n
