import numpy as np
import pytest
from scipy.linalg import expm
from scipy.stats import binom

from . import face_probe as probe, law, source_reader as reader


@pytest.mark.parametrize('species', law.FRAMED)
def test_framed_pulses_against_the_dilation_of_the_phased_native_write(species):
    # Rebuild the collar echo directly from the labelled write, independently
    # of the pulse compiler's rephased hopping block.
    source = probe.fixture()[0][0]
    cost = law.framed_cell_cost(species, source)
    base = law.seam_at(0, species.rule, species.kappa)
    left = np.array([a for a, _ in base.loads])
    transfer = left[None, :] - np.tile(left, len(base.labels))[:, None]
    indices = [base.loads.index(x) for x in ((1, 0), (0, 1))]
    for a, b in law.CELL_SEAMS:
        write = base.W * (-2 * cost[b, a])**transfer
        echo = np.block([[np.zeros((4,4)), write.conj().T], [write, np.eye(len(write))-write@write.conj().T]])
        generator = echo @ base.G @ echo
        for sixths in (1, 3, 6, 9):
            full = expm((-1j*np.pi*sixths/6)*generator) @ base.J
            expected = probe.port_pulse(species, cost, a, b, sixths)
            actual = np.zeros((len(full),2), dtype=complex)
            actual[indices] = expected[np.ix_((a,b), (a,b))]
            np.testing.assert_allclose(full[:,indices], actual, atol=1e-12, rtol=0)


@pytest.mark.parametrize('species,turns', [(law.A,15), (law.B,10)])
def test_source_return_and_which_source_detector(species, turns):
    result = probe.joint_run(species)
    assert result['controlled_sign_circuits'] == turns
    assert (result['active_path'], result['bypass']) == ([0,11,5,0], 1)
    records = result['readings']
    assert [(records[k]['registered_return'], records[k]['probe_readout_TV']) for k in (0,3,6)] == [
        (1,0), (.5,1), (0,0)]


def test_report_only_decoder_on_native_pulses_and_hostile_transcripts():
    source = np.array([0,2,1,1,1,2,1,0,1,1,0,2])
    record = reader.native_transcript(source)
    assert np.array_equal(reader.decode_ports(record), source)
    assert np.array_equal(reader.decode_ports((np.uint64(record[0]), *record[1:])), source)
    for bad in (record[:-1], (*record, 0), (47, *record[1:]), (True, *record[1:]), (0.25, *record[1:])):
        with pytest.raises(ValueError):
            reader.decode_ports(bad)
    # All parity bits zero and all second-stage residues k=0 decode to
    # all twos (s+30=36). Change a single face sign to violate the legal total.
    _, rows, _, _, _ = reader.geometry()
    empty = list(reader.native_transcript([2]*12))
    empty[len(rows)] = reader.instrument((rows[0],),5)[0]
    with pytest.raises(ValueError, match='legal'):
        reader.decode_ports(empty)


def test_swapped_sharp_source_detector_ports_fail_even_when_variation_is_unchanged(monkeypatch):
    native = probe.port_pulse

    def swapped(species, cost, active, bypass, sixths):
        pulse = native(species, cost, active, bypass, sixths)
        if sixths == 9:
            pulse[[active, bypass]] = pulse[[bypass, active]]
        return pulse

    monkeypatch.setattr(probe, 'port_pulse', swapped)
    with pytest.raises(AssertionError, match='incorrect port'):
        probe.joint_run(law.B)


@pytest.mark.parametrize('species', law.FRAMED)
def test_single_circuit_count_probabilities_with_native_splitter_and_analyser(species):
    probabilities = reader.count_lookup(species)[1]
    for face_id, face in enumerate(law.faces()):
        active, bypass, path = reader.instrument((face_id,), 1)
        outside = sorted(set(range(law.PORTS)) - set(face))
        for face_sum, probability in enumerate(probabilities):
            # Fill the three face ports and the complementary nine to total twelve.
            source = np.zeros(law.PORTS, dtype=int)
            for ports, total in ((face, face_sum), (outside, law.PORTS - face_sum)):
                for i, port in enumerate(ports):
                    source[port] = min(2, max(0, total - 2*i))
            cost = law.framed_cell_cost(species, source)
            state = probe.port_pulse(species, cost, active, bypass, 3)[:, bypass]
            state = probe.path_operator(species, cost, path) @ state
            state = probe.port_pulse(species, cost, active, bypass, 9) @ state
            expected = np.zeros(law.PORTS)
            expected[[active, bypass]] = [probability, 1 - probability]
            np.testing.assert_allclose(abs(state)**2, expected, rtol=0, atol=1e-12)


def test_all_pair_paths_measure_the_requested_flux_even_in_a_different_port_chart():
    from itertools import combinations
    source = probe.fixture()[0][1]
    unphased = law.framed_cell_cost(law.B, source)
    rephase = np.exp(1j*np.arange(12)**2)
    cost = rephase[:,None]*unphased*rephase.conj()
    for word in combinations(reader.geometry()[1], 2):
        a, z, path = reader.instrument(word, 5)
        read = probe.path_operator(law.B, cost, path)
        units = sum(sum(source[list(law.faces()[f])]) + 30 for f in word)
        expected = np.eye(12, dtype=complex)[:,[a,z]]
        expected[:,0] *= np.exp(2j*np.pi * law.B.load * 5 * units / 60)
        np.testing.assert_allclose(read[:,[a,z]], expected, atol=1e-12, rtol=0)


def test_legal_path_with_wrong_winding_is_rejected(monkeypatch):
    row = reader.geometry()[1][0]
    original = probe.itinerary
    with monkeypatch.context() as patch:
        patch.setattr(probe, 'itinerary', lambda faces, turns: original(faces, turns - 1))
        reader.instrument.cache_clear()
        with pytest.raises(ArithmeticError, match='different winding'):
            reader.instrument((row,), 5)
    reader.instrument.cache_clear()


def test_every_possible_binary_history_against_the_forward_face_signs():
    incidence, rows, _, _, _ = reader.geometry()
    grid = reader._legal_grid()
    residues = (grid @ incidence[list(rows)].T + 30) % 4
    places = 1 << np.arange(len(rows))
    prefixes = (residues % 2) @ places
    histories = accepted = 0
    for prefix in range(1 << len(rows)):
        parity = (prefix // places) % 2
        queries = list(reader._second_queries(parity))
        tails = np.arange(1 << len(queries))
        records = np.empty((len(tails), len(rows) + len(queries)), dtype=int)
        for i, face in enumerate(rows):
            active, bypass, _ = reader.instrument((face,), 10)
            records[:, i] = active if parity[i] else bypass
        group = np.flatnonzero(prefixes == prefix)
        expected = np.zeros(len(group), dtype=int)
        for i, (_, word) in enumerate(queries):
            active, bypass, _ = reader.instrument(word, 5)
            records[:, len(rows) + i] = np.where((tails >> i) & 1, active, bypass)
            # The queried residues always sum to an even number of quarter turns.
            face_sum = residues[np.ix_(group, [rows.index(face) for face in word])].sum(axis=1)
            expected += ((face_sum // 2) % 2) << i
        decoded, valid = reader._classify_common_prefix(records)
        np.testing.assert_array_equal(np.flatnonzero(valid), np.sort(expected))
        np.testing.assert_array_equal(decoded[expected], grid[group])
        histories += len(tails)
        accepted += int(valid.sum())
    assert (histories, accepted) == (8_390_656, 73_791)


@pytest.mark.parametrize('species', law.FRAMED)
def test_count_decisions_and_actual_binomial_tails(species):
    incidence = reader.geometry()[0]
    lookup, p = reader.count_lookup(species)
    tails = []
    for s, prob in enumerate(p):
        region = np.flatnonzero(lookup == s)
        tails.append(binom.cdf(region[0]-1, reader.TRIALS, prob) + binom.sf(region[-1], reader.TRIALS, prob))
    assert 20*max(tails) <= reader._count_error_ppb(species)/10**9 <= .01
    for source in probe.fixture()[0]:
        counts = np.rint(reader.TRIALS*p[incidence@source]).astype(int)
        np.testing.assert_array_equal(reader.decode_counts(species,counts), source)
        counts[0] = reader.TRIALS if counts[0] < reader.TRIALS/2 else 0
        with pytest.raises(ValueError):
            reader.decode_counts(species,counts)
