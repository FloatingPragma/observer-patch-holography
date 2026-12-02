from collections import Counter
from fractions import Fraction
import json

import networkx as nx
import numpy as np
import pytest
import sympy as sp
from scipy.linalg import eigh
from scipy.stats import binom

from . import gateway_interference as replay, gateway_release as release, gateway_release_bound as bounds, law
from .gateway_flux import Loops, apparatus
from .gateway_meter import Meter, TRIALS, decode, decode_counts, templates
from .gateway_release_bound import certificate


@pytest.mark.parametrize('level,residue', [(0, 8), (1, 16), (2, 16)])
def test_sphere_image_and_gauge_kernel_over_the_composite_ring(level, residue):
    loops = Loops(level)
    n = len(loops.faces)
    assert Counter(map(len, loops.faces))[5] == 12
    assert sorted(set(map(len, loops.faces))) == ([5] if level == 0 else [5, 6])
    assert int(loops.offset.sum()) % 20 == residue
    with pytest.raises(ValueError, match='sphere sum'):
        loops.solve([0] * n)
    # Each nonroot face can receive one unit with only the opposite change at the root.
    for i in range(1, n):
        observed = loops.offset.copy()
        observed[0] -= 1
        observed[i] += 1
        edges = loops.solve(observed)
        np.testing.assert_array_equal((loops.incidence @ edges + loops.offset) % 20, observed % 20)
        with pytest.raises(ValueError, match='nonzero cycle'):
            loops.lift_gauge(edges)
    phi = (np.arange(loops.car.cells)**2 + 5) % 20
    gradients = [phi[b//12] - phi[a//12] for a, b in loops.gates]
    np.testing.assert_array_equal(loops.lift_gauge(gradients), (phi-phi[0]) % 20)
    with pytest.raises(ValueError):
        loops.solve([0.0] * n)


def test_finite_count_gates_and_inconsistent_histories():
    loops = Loops(0)
    table = templates(law.B)
    counts = np.rint(TRIALS*table[loops.offset]).astype(int)
    solved = decode_counts(loops, counts)
    loops.lift_gauge(solved)
    incompatible = counts.copy()
    incompatible[0] = np.rint(TRIALS*table[(loops.offset[0]+1) % 20])
    with pytest.raises(ValueError, match='sphere sum'):
        decode_counts(loops, incompatible)
    for invalid in (counts[:-1], counts.astype(float), -counts, counts + TRIALS):
        with pytest.raises(ValueError):
            decode_counts(loops, invalid)
    mixed = counts.tolist()
    mixed[0][0] = True
    with pytest.raises(ValueError):
        decode_counts(loops, mixed)
    # All four adverse corners of the Hoeffding window about each residue.
    for x in (-1, 1):
        for y in (-1, 1):
            readings = (table + np.array([x,y]) / 30).clip(0, 1)
            np.testing.assert_array_equal(decode(law.B, readings), np.arange(20))


def test_an_oriented_reference_is_needed_and_unphysical_controls_are_rejected():
    loops = Loops(0)
    meter = Meter(loops)
    path = loops.walks[0]
    bypass, tri = apparatus(path)
    z = meter.ports(law.B, path, bypass, {})
    np.testing.assert_allclose(meter.ports(law.B, path[::-1], bypass, {}), z, atol=1e-12)
    expected = meter.ports(law.B, tri[:-1]+path, bypass, {})
    opposite = meter.ports(law.B, tri[::-1][:-1]+path, bypass, {})
    assert abs(expected[0] - opposite[0]) > 0.1
    for bad in ({tuple(path[:2]): 0.25}, {(-1,500): 1}, {tuple(path[1::-1]): True}):
        with pytest.raises(ValueError):
            meter.ports(law.B, path, bypass, bad)
    gate = tuple(sorted(path[:2]))
    for residue in (np.uint64(10), np.iinfo(np.int64).min, np.uint64(2**64 - 1)):
        for route in (path, path[::-1]):
            actual = meter.ports(law.B, route, bypass, {gate: residue})
            expected = meter.ports(law.B, route, bypass, {gate: int(residue) % law.MOD})
            np.testing.assert_array_equal(actual, expected)
    with pytest.raises(ValueError, match='unused bypass'):
        meter.ports(law.B, path, path[1], {})
    with pytest.raises(ValueError, match='nonseam'):
        meter.ports(law.B, (path[0], loops.car.n+1, path[0]), bypass, {})


def test_permuted_passive_detectors_fail_even_when_aggregate_bounds_survive(monkeypatch):
    loops = Loops(1)
    native = bounds._history
    detector = release.first_arrival(loops.car, loops.walks[0][0], tuple(sorted(loops.walks[0][:2])))['port']
    labels = np.arange(loops.car.n)
    other = labels[labels != detector]
    labels[other] = other[::-1]

    def relabelled(*args):
        for counts in native(*args):
            yield counts[labels]

    monkeypatch.setattr(bounds, '_history', relabelled)
    with pytest.raises(ArithmeticError, match='labelled native port'):
        release.summary(loops)


@pytest.mark.parametrize('level', [0, 1, 2])
def test_exported_decision_on_the_labelled_native_distributions(level, monkeypatch, capsys):
    loops = Loops(level)
    monkeypatch.setattr('sys.argv', ['gateway_interference', '--passive-test', str(level)])
    replay.main()
    rule = json.loads(capsys.readouterr().out)
    start, end = loops.walks[0][:2]
    assert (rule['cells'], rule['charge'], rule['initial_port'], rule['twisted_gateway'],
            rule['twist_in_twentieths'], rule['exposure']) == (loops.car.cells, -3, start, [start, end], 10, 20)
    mask = int.from_bytes(bytes.fromhex(rule['event_mask_lsb0_hex']), 'little')
    ports = [i for i in range(loops.car.n) if mask & (1 << i)]
    assert rule['event_ports'] == ports
    assert mask.bit_count() == len(ports) == rule['event_size']
    _, records = release.releases(loops)
    p, q = records['b'][:, -1, :][:, ports].sum(axis=1)
    lo = Fraction(rule['published_hit_probability_lower_ppb'], 10**9)
    hi = Fraction(rule['twisted_hit_probability_upper_ppb'], 10**9)
    assert p >= float(lo) > float(hi) >= q
    n, k = rule['shots'], rule['minimum_hits_for_published']
    margin = min(lo - Fraction(k-1, n), Fraction(k, n) - hi)
    assert margin > 0 and 2*n*margin**2 >= 5
    assert max(binom.cdf(k-1, n, p), binom.sf(k-1, n, q)) < np.exp(-5)


def test_passive_command_rejects_receipt_with_exchanged_detector_ids(tmp_path, monkeypatch):
    stored = json.loads(replay.RECEIPT.read_text(encoding='utf-8'))
    rule = stored[0]['passive_half_turn_test']['certified_free_readings'][-1]['binary_test']
    mask = bytearray.fromhex(rule['event_mask_lsb0_hex'])
    assert (mask[0] & 3) in (1, 2)
    mask[0] ^= 3
    rule['event_mask_lsb0_hex'] = mask.hex()
    altered = tmp_path / 'receipt.json'
    altered.write_text(json.dumps(stored), encoding='utf-8')
    monkeypatch.setattr(replay, 'RECEIPT', altered)
    monkeypatch.setattr('sys.argv', ['gateway_interference', '--passive-test', '0'])
    with pytest.raises(SystemExit, match='stored detector event'):
        replay.main()


def test_exact_arrival_polynomial_against_individually_enumerated_shortest_paths():
    loops = Loops(0)
    start, end = loops.walks[0][:2]
    gate = tuple(sorted((start,end)))
    result = release.first_arrival(loops.car, start, gate)
    graph = nx.Graph()
    graph.add_edges_from(loops.car.seams)
    paths = list(nx.all_shortest_paths(graph, start, result['port']))
    assert len(paths) == result['shortest_paths'] == 12
    assert {len(p)-1 for p in paths} == {result['seam_distance']}
    z = sp.Symbol('z')
    polynomials = []
    for twist in (0,10):
        phase = [sum(law.seam_units(law.B, a, b) + twist*(tuple(sorted((a,b))) == gate)
                     for a,b in zip(path,path[1:])) % 20 for path in paths]
        polynomials.append(sum(z**((u-v) % 20) for u in phase for v in phase))
    diff = sp.rem(polynomials[0]-polynomials[1], sp.cyclotomic_poly(20,z),z)
    assert [int(diff.coeff(z,k)) for k in range(8)] == result['coefficient_in_z']
    assert diff != 0


def test_passive_records_against_dense_spectral_evolution():
    loops = Loops(0)
    start, end = loops.walks[0][:2]
    witness, records = release.releases(loops)
    bound = certificate(loops, witness['port'], include_event=True)[-1]
    decision = bound['binary_test']
    base = law.one_load_generator(loops.car, law.B).toarray()
    for case in range(2):
        h = base.copy()
        if case:
            h[start,end] *= -1
            h[end,start] *= -1
        values, vectors = eigh(h)
        for i,t in enumerate((1,5,20)):
            amplitudes = vectors @ (np.exp(-1j*t*values) * vectors[start].conj())
            np.testing.assert_allclose(abs(amplitudes)**2, records['b'][case,i], rtol=0, atol=1e-12)
        p = sum(abs(amplitudes[decision['event_ports']])**2)
        threshold = decision['minimum_hits_for_published'] - 1
        error = (binom.cdf if case == 0 else binom.sf)(threshold, decision['shots'], p)
        assert error <= np.exp(-5)
