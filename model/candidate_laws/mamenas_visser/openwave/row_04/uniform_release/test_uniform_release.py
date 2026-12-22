from fractions import Fraction
from functools import cache
from itertools import product
import json

import numpy as np
import pytest

from model.candidate_laws.mamenas_visser import candidate as law

from . import __main__ as experiment
from .coverage import (PORTS, SEAMS, eventual_singleton, occupation_law, quarter_swap_walk,
                       subset_counts, untouched_histogram)


def test_full_coverage_and_first_passage_by_another_route():
    edges = [(1 << a) + (1 << b) for a, b in SEAMS]

    @cache
    def hit_one(used):
        count = used.bit_count()
        if count >= PORTS - 1:
            return Fraction(count == PORTS - 1)
        expanding = [used | edge for edge in edges if used | edge != used]
        return sum(hit_one(mask) for mask in expanding) / len(expanding)

    facts = subset_counts()
    assert eventual_singleton(facts) == hit_one(0) == Fraction(797406667, 843873030)
    for n in range(4):
        brute = [0] * (PORTS + 1)
        for sequence in product(SEAMS, repeat=n):
            visited = set().union(*sequence)
            brute[PORTS - len(visited)] += 1
        assert untouched_histogram(n, facts) == brute
    # Marginal check at all recorded times uses one port's appointment rate alone.
    for n in experiment.APPOINTMENTS:
        hist = untouched_histogram(n, facts)
        assert sum(k * count for k, count in enumerate(hist)) == PORTS * 25**n


@pytest.mark.parametrize("s", [0., .37, 1., 2**.5])
def test_direct_kraus_reduction_on_each_ordered_seam(s):
    for edge in experiment.EDGES:
        operators = law.seam_kraus(edge, s)
        for tag, k in enumerate(operators):
            for read, sector in enumerate(law.SECTORS):
                np.testing.assert_allclose(k.conj().T @ sector @ k, (tag == read) * sector, atol=2e-14)
        turned = law.channel(operators, experiment.COHERENT)
        assert law.probability(turned, experiment.PLUS) == pytest.approx(.5, abs=2e-14)
        assert law.probability(turned, turned) == pytest.approx(.5, abs=2e-14)


def test_quarter_swap_sector_kernel_on_entangled_input():
    a, b = SEAMS[0]
    rng = np.random.default_rng(51)
    psi = rng.normal(size=36) + 1j * rng.normal(size=36)
    rho = np.outer(psi, psi.conj()) / np.vdot(psi, psi)
    effects = [[np.kron(left, right) for right in law.SECTORS] for left in law.SECTORS]

    def records(state):
        return np.array([[law.probability(state, effect) for effect in row] for row in effects])

    before = records(rho)
    for edge in ((a, b), (b, a)):
        after = law.exchange_control(law.seam_kraus(edge, .91), rho, .25)
        np.testing.assert_allclose(records(after), .75 * before + .25 * before.T, atol=2e-14)
    walk = quarter_swap_walk()
    np.testing.assert_allclose(walk.sum(axis=1), 1)
    np.testing.assert_allclose(np.linalg.matrix_power(walk, 5000), 1 / PORTS, atol=2e-14)


def test_uncensored_acquisition_and_singleton_decoders():
    data = json.loads(experiment.RECEIPT.read_text())
    experiment.check_measurements(data)
    records = data["committed_acquisition"]
    counts = records["drawn_counts_in_bitmask_order"]
    assert len(counts) == 1 << PORTS and sum(counts) == experiment.WORD_SHOTS
    assert np.array_equal([sum(c for mask, c in enumerate(counts) if mask.bit_count() == k)
                           for k in range(PORTS + 1)], records["drawn_counts_by_occupation_0_to_12"])
    for bias, probabilities in records["computed_occupation_given_coverage_by_independent_sector_one_probability"].items():
        chance = Fraction(bias)
        assert [Fraction(p) for p in probabilities] == occupation_law(chance)
        assert sum(map(Fraction, probabilities)) == 1
    for history in data["literal_histories"]:
        seen = set()
        for i, aa, bb, ab, left, right in history["booking_index_aa_bb_ab_tag_a_tag_b"]:
            assert all(0 <= value <= experiment.BOOKING_SHOTS for value in (aa, bb, ab))
            for port, value in zip(experiment.EDGES[i], (left, right), strict=True):
                assert (value is None) == (port in seen)
                if port not in seen:
                    assert value == history["fresh_terminal_sector_read"][port]
                seen.add(port)


def test_scientific_gate_rejects_a_nonpinching_law(monkeypatch):
    original = law.seam_kraus

    def uninformative(edge, contrast):
        w = sum(original(edge, contrast))
        # This fair-coin instrument has the same unitary sum used by the
        # companion control, so the mutation reaches the scientific check.
        return (1 + 1j) / 2 * w, (1 - 1j) / 2 * w

    monkeypatch.setattr(law, "seam_kraus", uninformative)
    with pytest.raises(ValueError):
        experiment.run()
