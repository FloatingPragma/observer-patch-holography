from itertools import product
from math import comb

import numpy as np
import pytest

from . import gateway_write as write
from . import law


def test_complete_write_laws_against_the_registered_sampler():
    assert write.write_audit() == {
        'a': {'count_blocks': 960, 'signed_write_comparisons': 360, 'output_port_probabilities_compared': 635040},
        'b': {'count_blocks': 540, 'signed_write_comparisons': 120, 'output_port_probabilities_compared': 17280}}


@pytest.mark.parametrize('d', (2, 3))
def test_all_count_sectors_embed_together_with_the_signed_contrast_record(d):
    pairs = list(product(range(d + 1), repeat=2))
    offsets = np.cumsum([0] + [comb(d, n) * comb(d, m) for n, m in pairs])
    sector = dict(zip(pairs, (slice(a, b) for a, b in zip(offsets, offsets[1:]))))
    full = 2 ** (2 * d)
    tagged = np.zeros((2 * d + 1, full, full), complex)
    chart = np.exp(2j * np.pi * np.outer(range(d), range(d)) / d) / np.sqrt(d)
    for left, right in pairs:
        tagged[d + left - right, sector[write.output_counts(left, right)], sector[left, right]] = (
            write.write_block(chart, left, right))
    matrix = tagged.reshape(-1, full)
    np.testing.assert_allclose(matrix.conj().T @ matrix, np.eye(full), rtol=0, atol=1e-12)
    # Dropping the tag *coherently* identifies overlapping ranges of the
    # (2,0) write and (1,1) idle map. Tracing a pointer dephases unequal tags.
    erased = tagged.sum(axis=0)
    collision = erased[:, sector[1, 1]].conj().T @ erased[:, sector[2, 0]]
    np.testing.assert_allclose(np.linalg.svd(collision, compute_uv=False), 1, atol=1e-12)


def test_reference_marginal_and_port_law_of_a_coherent_write():
    # The input reference labels the three orthogonal two-mode giver states.
    before = np.eye(3) / np.sqrt(3)
    after = write.write_block(np.eye(3), 2, 0) @ before
    np.testing.assert_allclose(after.conj().T @ after, np.eye(3) / 3)
    law_of_ports = write.port_probabilities(law.A, 1, 1, after)
    np.testing.assert_allclose(law_of_ports.sum(), 1)
    # Splitting an antisymmetric pair in a common chart forbids equal ports.
    np.testing.assert_allclose(np.diag(law_of_ports), 0, atol=1e-14)
    observed_separately = sum(write.port_probabilities(law.A, 1, 1, col * np.sqrt(3)) for col in after.T) / 3
    np.testing.assert_allclose(law_of_ports, observed_separately, atol=1e-14, rtol=0)


def test_fermion_sign_and_reversed_chart():
    theta = 0.41
    chart = np.diag([1, np.exp(1j * theta)])
    left = write.write_block(chart, 2, 0)[:, 0].reshape(2, 2)
    right = write.write_block(chart, 0, 2)[:, 0].reshape(2, 2)
    np.testing.assert_allclose(left, [[0, np.exp(1j * theta) / np.sqrt(2)], [-1 / np.sqrt(2), 0]], atol=1e-14)
    np.testing.assert_allclose(right, left.T.conj(), atol=1e-14)


@pytest.mark.parametrize('chart,left,right', [(0, 2, 0), (np.eye(4), 2, 0), (np.zeros((2, 2)), 2, 0),
                                             (np.eye(2), 3, 0), (np.eye(2), True, 0)])
def test_write_rejects_out_of_domain_inputs(chart, left, right):
    with pytest.raises(ValueError):
        write.write_block(chart, left, right)


def test_deferred_read_rejects_absent_probability_and_wrong_counts():
    with pytest.raises(ValueError):
        write.port_probabilities(law.A, 1, 1, np.zeros(9))
    with pytest.raises(ValueError):
        write.port_probabilities(law.A, 1, 1, np.ones(3))
    with pytest.raises(ValueError):
        write.port_probabilities(law.A, 1, 1, np.zeros((9, 0)))
    with pytest.raises(ValueError):
        write.port_probabilities(law.B, 3, 0, np.ones(1))


def test_counts_keep_their_type_checks_after_cached_valid_reads():
    state = np.array([1., 0.])
    write.port_probabilities(law.B, 1, 0, state)
    for left, right in [(True, 0), (1, 0.0), (np.bool_(True), 0), (1, np.float32(0))]:
        with pytest.raises(ValueError):
            write.port_probabilities(law.B, left, right, state)
    with pytest.raises(ValueError):
        write.port_probabilities(law.REGISTERED, 1, 0, np.ones(1))
    for left, right in product(range(3), repeat=2):
        unsigned = np.uint8(left), np.uint8(right)
        assert write.output_counts(*unsigned) == write.output_counts(left, right)
        np.testing.assert_array_equal(write.write_block(np.eye(2), *unsigned),
                                      write.write_block(np.eye(2), left, right))


def test_native_split_and_reread_on_all_port_records():
    assert write.coincidence_audit() == {
        'charts_directions_and_bits': 240, 'joint_four_port_entries': 4976640, 'coincidence_on_write': '0',
        'classical_feedforward': {'matching_four_port_laws': 240, 'parallel_reply_coincidence': '1/6',
                                  'unreported_first_port_coincidence': '1/12'},
        'separable_minimum': '1/18', 'separable_maximum': '1/9', 'coincidence_on_reread': '2/27'}


def test_receiver_needs_the_first_port_to_reproduce_the_split_table():
    chart = write.gateways.group()[0][17]
    reference = write.split_pair_records(chart, from_right=True, exchange=True)
    for reply, first_coincidence in (('opposite', 0), ('parallel', 1 / 6), ('unreported', 1 / 12)):
        control = write.feedforward_records(chart, from_right=True, exchange=True, reply=reply)
        first = control.sum(axis=(2, 3))
        np.testing.assert_allclose(first.sum(axis=0), np.ones(12) / 12)
        np.testing.assert_allclose(first.sum(axis=1), np.ones(12) / 12)
        assert np.trace(first) == pytest.approx(first_coincidence)
        if reply == 'opposite':
            np.testing.assert_allclose(control, reference, rtol=0, atol=1e-14)
        else:
            assert abs(control - reference).sum() / 2 >= 0.08


def test_comparison_requires_a_matched_chart_and_retains_each_conditional_pair():
    with pytest.raises(ValueError):
        write.split_pair_records([0] * 12)
    rotation = next(r for r in write.gateways.group()[0] if all(r[i] != i for i in range(12)))
    history = write.split_pair_records(rotation)
    first = history.sum(axis=(2, 3))
    raw_labels = first[:, np.argsort(rotation)]
    assert np.trace(raw_labels) > 1e-3
    own = np.array([write.gateways.own(law.B, p) for p in range(12)])
    for (p, q), weight in np.ndenumerate(first):
        branch = np.kron(own[p], own[q])
        expected = write.port_probabilities(law.B, 1, 1, branch)
        np.testing.assert_allclose(history[p, q], weight * expected, atol=1e-14, rtol=0)


def test_native_split_draws_and_both_private_records_on_the_seeded_federation(monkeypatch):
    gateways = write.gateways
    sphere = gateways.Sphere(0)
    seed = gateways.SEEDS[0]
    original = gateways.write_and_read
    draws = []

    def observe(species, giver, taker, chart, rng):
        if species != law.B:
            return original(species, giver, taker, chart, rng)

        class Draw:
            def choice(self, size, *, p):
                pick = rng.choice(size, p=p)
                draws.append((p.reshape(12, 12).copy(), divmod(int(pick), 12)))
                return pick

        return original(species, giver, taker, chart, Draw())

    monkeypatch.setattr(gateways, 'write_and_read', observe)
    shared, histories, _ = gateways.run_contents(sphere, seed)
    local = [{(gate, event): b for gate, event, _, b in events} for events in histories]
    maps = gateways.group()[0]
    count = 0
    for event, row in enumerate(shared):
        for gate in np.concatenate(sphere.by_colour):
            _, contrast, bit = row[gate]
            if abs(contrast) != 2:
                continue
            actual, chosen = draws[count]
            count += 1
            rotation = maps[sphere.chart[gate]]
            chart = write.turns.rotation_on_code(rotation, (law.B,))
            counts = (2, 0) if contrast == 2 else (0, 2)
            split = write.write_block(chart, *counts)[:, 0]
            expected = write.port_probabilities(law.B, 1, 1, split)
            np.testing.assert_allclose(actual if contrast == 2 else actual.T, expected, rtol=0, atol=1e-12)
            left, right = chosen if contrast == 2 else chosen[::-1]
            assert rotation[left] != right
            if bit:
                left, right = rotation.index(right), rotation[left]
            assert local[sphere.gu[gate]][gate, event] == (left,)
            assert local[sphere.gv[gate]][gate, event] == (right,)
    assert 0 < count == len(draws)
