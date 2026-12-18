"""Check the profile proof against all counters and occupations on four homes."""

from itertools import combinations, product

import numpy as np
import pytest
from scipy.sparse import csr_matrix

from ...reciprocal_seam_v6.geometry import load_sphere
from ..reader import Band
from .law import LABELS, Law, hopping
from .prepare import agree, gate_bound
from .selection import check_cuts, margins, select, transport_bounds


def test_entire_counter_table_and_a_real_quantum_contact():
    law = Law()
    i, j = np.array(list(combinations(range(4), 2))).T
    g = dict(n=4, ei=i, ej=j, corner_loops=list(combinations(range(4), 3)))
    rng = np.random.default_rng(202)
    u = rng.normal(size=(8, 8)) + 1j * rng.normal(size=(8, 8))
    t = csr_matrix((u + u.conj().T) / 4)
    result = select(g, t, law)
    assert result.magnitude == 2 and all(result.isolated.values())
    assert np.max(abs(law.bond() - law.bond().T)) == 0
    reference = law.filled_energy(t, [2] * 4)
    exact = np.hypot([8, 12], min(abs(np.linalg.eigvalsh(t.toarray()))))
    for label, gap in zip(("colour", "weak"), exact, strict=True):
        assert result.added[label].low <= gap <= result.added[label].high
    # In a profile the negative eigenvalues give the unrestricted energy minimum.
    # Adding one fermion occupies the lowest positive level, removing one is tied.
    dense = t.toarray()
    for q in product(LABELS, repeat=4):
        cost = law.cost * sum(x*x for x in q)
        first = []
        for strength, copies in ((4, 3), (6, 2)):
            flip = np.diag(np.repeat(q, 2)) * strength
            k = np.block([[dense, flip], [flip, -dense]])
            values = np.linalg.eigvalsh(k)
            assert np.allclose(values, -values[::-1], atol=1e-12)
            cost += copies * values[:8].sum()
            first.append(values[8])
        assert cost - reference >= sum(result.margins.get(abs(x), 0) for x in q) - 1e-10
        penalty = 2 * sum((q[x] - q[y])**2 for x, y in zip(i, j, strict=True))
        if max(q) == min(q) and abs(q[0]) == 2:
            assert abs(cost - reference) < 1e-10
            np.testing.assert_allclose(first, exact)
        else:
            assert cost + penalty - reference >= result.other_profiles - 1e-10
            assert np.all(cost + penalty - reference + first > exact)

    operator = law.bond()
    diff = np.subtract.outer(LABELS, LABELS).ravel()
    assert np.linalg.eigvalsh(operator - np.diag(2*diff**2)).min() > -1e-12
    assert np.array_equal(operator[:, diff == 0], np.zeros((49, 7)))
    assert np.max(abs(operator @ np.diag(diff) - np.diag(diff) @ operator)) > 1
    assert np.array_equal(operator, operator[::-1, ::-1])
    with pytest.raises(ValueError, match="cover"):
        check_cuts(dict(g, corner_loops=g["corner_loops"][:-1]))


@pytest.mark.parametrize("level", [1, 2, 3, 4])
def test_spheres_phase_changes_and_transport_rephasing(level):
    g = load_sphere(level)
    t = hopping(g)
    result = select(g, t)
    assert result.magnitude == 2 and min(result.margins.values()) > 1.22
    assert all(result.isolated.values())
    assert result.added["colour"].low == 8
    assert result.added["weak"].low == 12
    assert result.other_profiles > 7.22
    root, depth = agree(g)
    assert g["ballot"][root] == max(g["ballot"]) and depth <= 86
    errors = [gate_bound(transport_bounds(t), 2*strength, copies, Band(0.09999, 0.10001), 16384)
              for strength, copies in Law().blocks().values()]
    assert sum(e.missed_weight for e in errors) < 0.000351
    assert select(g, t, Law(cost=8)).magnitude == 3
    assert select(g, t, Law(cost=60)).magnitude == 0
    assert select(g, t, Law(exchange=0)).magnitude == 0
    # A pure change of home frames must have no effect on the selection.
    theta = np.random.default_rng(5).uniform(-np.pi, np.pi, g["n"])
    s = hopping(g, theta[g["ei"]] - theta[g["ej"]])
    rephased = select(g, s)
    assert rephased.magnitude == result.magnitude
    for q in result.margins:
        assert abs(rephased.margins[q] - result.margins[q]) < 1e-10


def test_cost_in_the_uncertain_region_does_not_decide_a_phase():
    g = load_sphere(1)
    t = hopping(g)
    m = margins(transport_bounds(t), Law(), 2)
    boundary = 12 + m[1] / 3
    with pytest.raises(ValueError, match="unresolved"):
        select(g, t, Law(cost=boundary))
    with pytest.raises(ValueError, match="sign patterns"):
        select(g, t, Law(contact=0))
    with pytest.raises(ValueError, match="Nonnegative"):
        Law(contact=-1.)
