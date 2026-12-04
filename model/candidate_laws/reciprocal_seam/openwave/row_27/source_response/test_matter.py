"""Independent unitary reconstruction of the complete exit and side records."""
import itertools

import numpy as np
from scipy.linalg import expm
import sympy as sp

from model.candidate_laws.reciprocal_seam.openwave.row_27.source_response import matter as m


def matrix_acquisition(chart, opening, k, quadrature, sign, echo=False):
    """Assemble local Hamiltonian matrices from occupancy and charge conservation."""
    state = {opening: 1.0}

    def book(a, b, exposure):
        i, j = chart.owners.index(a), chart.owners.index(b)
        edge = chart.edges.index(tuple(sorted((a, b))))

        def partner(word):
            stocks, flux = map(list, word)
            increment = m.CHARGE_THIRDS[stocks[j]] - m.CHARGE_THIRDS[stocks[i]]
            stocks[i], stocks[j] = stocks[j], stocks[i]
            flux[edge] += increment if a < b else -increment
            return tuple(stocks), tuple(flux)

        basis = sorted(state.keys() | {partner(word) for word in state})
        generator = np.zeros((len(basis), len(basis)))
        for col, word in enumerate(basis):
            stocks = word[0]
            generator[col, col] += 8 * (m.LOADS[stocks[i]] - m.LOADS[stocks[j]])**2 + 0.5
            generator[basis.index(partner(word)), col] -= 0.5
        assert np.array_equal(generator, generator.T)
        outgoing = expm((-1j * np.pi * exposure / 6) * generator) @ [
            state.get(word, 0) for word in basis]
        return {word: amp for word, amp in zip(basis, outgoing, strict=True) if abs(amp) > 1e-12}

    a, mid, x, y, transit, b = chart.rim
    state = book(a, b, 3)
    for word in state:
        if word[0][chart.owners.index(b)] == m.VACANT:
            state[word] *= 1j**quadrature
    pulse = [(a, mid, 6), (b, transit, 6), (mid, chart.leaf, k)]
    if echo:
        pulse.append((mid, chart.leaf, -k))
    pulse.extend([(mid, x, 6), (transit, y, 6), (x, y, 3 * sign)])
    for aa, bb, exposure in pulse:
        state = book(aa, bb, exposure)
    outcomes = {}
    for (stocks, _flux), amplitude in state.items():
        key = chart.owners[stocks.index(m.VACANT)], stocks[chart.owners.index(chart.leaf)]
        outcomes[key] = outcomes.get(key, 0) + abs(amplitude)**2
    return outcomes


def test_all_joint_records_against_independent_hamiltonian_exponentials():
    chart = m.instrument()
    for source, k, q, sign in itertools.product(("blank", "star", "star_loop", "relocated_hub"),
                                                (0, 1, -1, 3, 6), (0, 1), (-1, 1)):
        opening = m.prepare(chart, source)
        _, joint = m.acquire(chart, opening, k, quadrature=q, recombine=sign)
        observed = matrix_acquisition(chart, opening, k, q, sign)
        for key in joint.keys() | observed.keys():
            assert abs(float(joint.get(key, 0)) - observed.get(key, 0)) < 4e-13


def test_side_record_restores_conditional_visibility():
    chart = m.instrument()
    opening = m.prepare(chart, "star")
    colour = opening[0][chart.owners.index(chart.leaf)]
    first, second = chart.rim[2:4]
    for k in (1, -1, 3):
        retained = m.norm((1 + m.phase(-k)) / 2)
        differences = []
        for q in (0, 1):
            _, joint = m.acquire(chart, opening, k, quadrature=q)
            preserved = [joint[owner, colour] for owner in (first, second)]
            differences.append(preserved[1] - preserved[0])
            assert sp.expand(sum(preserved) - retained) == 0
            for owner in (first, second):
                assert sp.expand(joint[owner, m.WEAK_UP] - (1-retained)/4) == 0
            assert sp.expand(joint[chart.leaf, m.VACANT] - (1-retained)/2) == 0
        assert sp.expand(sum(d*d for d in differences) - retained**2) == 0
        echo = matrix_acquisition(chart, opening, k, 0, 1, echo=True)
        assert np.isclose(echo[second, colour], 1, rtol=0, atol=4e-13)


def test_openings_and_deposited_receipt():
    report = m.report()
    assert m.matches(m.OUT, report)
    openings = report["preparations"]
    assert [opening["electric_storage"] for opening in openings.values()] == ["0", "3/2", "57/2", "11/2"]
    assert openings["star"]["opening_stocks"] == openings["star_loop"]["opening_stocks"]
    assert openings["star"]["opening_stocks"] != openings["relocated_hub"]["opening_stocks"]
    for k in (0, 1, -1, 3):
        banks = {row["source"]: row["banks"] for row in report["readings"] if row["angle_pi_over_6"] == k}
        assert banks["star"] == banks["star_loop"] == banks["relocated_hub"]
    for row in report["readings"]:
        k, source = row["angle_pi_over_6"], row["source"]
        coherence = sp.sympify(row["normalized_coherence_squared"])
        expected = 1 if source == "blank" else (1 + sp.re(m.phase(k)))/2
        assert sp.simplify(coherence - expected) == 0
