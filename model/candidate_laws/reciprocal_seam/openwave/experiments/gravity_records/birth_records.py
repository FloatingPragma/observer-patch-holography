"""Exhaust the classical fine preparations of the two booked births."""

from fractions import Fraction as Q
from itertools import product
import json
from math import log
from pathlib import Path

import numpy as np
from scipy.optimize import linprog
from sympy import Matrix, ones

from ...row_26.four_routes.guards import census, coarse_rule
from ...row_26.guard_reconstruction import sphere_transfer as st
from ...row_26.guard_reconstruction.work import REFINEMENTS, resident_spectrum


def endpoint(matrix, target, signs, direction):
    """Use a floating LP only to find witnesses. Check both bounds exactly."""
    cost = direction * signs
    sol = linprog(
        np.array(cost, dtype=float).ravel(),
        A_eq=np.array(matrix, dtype=float),
        b_eq=np.array(target, dtype=float).ravel(),
        bounds=(0, None),
    )
    if not sol.success:
        raise ValueError(sol.message)

    def recover(values):
        return Matrix([Q(float(x)).limit_denominator(10**6) for x in values])

    p, dual = recover(sol.x), recover(sol.eqlin.marginals)
    assert min(p) >= 0 and matrix * p == target
    assert min(cost - matrix.T * dual) >= 0 and cost.dot(p) == target.dot(dual)
    return signs.dot(p), p


def acquire(archive):
    schedule = st.booking(st.TARGET)
    previous = None
    for radius in (3000, 7904):
        at = st.services(st.mounted_rows(archive, radius))
        assert st.is_source(st.TARGET, at)
        links = {tuple(sorted((x, y))) for x in st.TARGET for y in at(x)}
        assert previous is None or links == previous
        previous = links
        bonds = schedule + sorted(links - {tuple(sorted(e)) for e in schedule})
    stress = json.loads(
        (
            Path(st.__file__).resolve().parent.parent
            / "instrumented_survey/ordinary-stress.json"
        ).read_bytes()
    )
    assert sorted(map(tuple, stress["incident_and_crossing_bonds"])) == sorted(links)
    menu, words = census(schedule, [schedule[2], schedule[4]], coarse_rule())
    fine, signs, values = [], [], []
    for coarse, (pair, multiplicity) in words.items():
        records = list(product(*(REFINEMENTS[i] for i in coarse)))
        assert len(records) == multiplicity
        for v in records:
            # Give each owner its selected fine stock, then evolve all signed amplitudes.
            spectrum = resident_spectrum(
                tuple(range(6)),
                menu["owners"],
                bonds,
                schedule=schedule,
                refinements=tuple((x,) for x in v),
            )
            fine.append(v)
            signs.append(int(pair[0] == pair[1]))
            values.append([p for law in spectrum for p in law])
    A = Matrix(
        [
            [int(w[i] == v) for w in fine]
            for i in range(6)
            for v in sorted({w[i] for w in fine})
        ]
    )
    M = Matrix(values).T
    s = Matrix(signs)
    ranks = [A.rank(), A.col_join(M).rank(), A.col_join(s.T).rank()]
    assert len(set(fine)) == 132 and len(bonds) == 12 and ranks == [15, 15, 16]
    p0 = ones(len(fine), 1) / len(fine)
    lo, _ = endpoint(A, A * p0, s, 1)
    hi, _ = endpoint(A, A * p0, s, -1)
    x0 = s.dot(p0)
    assert (lo, x0, hi) == (Q(1, 11), Q(6, 11), 1)
    # Normalize to unit agreement slope. Both signs are feasible near the uniform reference.
    independent = A[list(A.T.rref()[1]), :]
    tangent = s - independent.T * (independent * independent.T).inv() * independent * s
    tangent /= s.dot(tangent)
    step = min(p0[i] / abs(d) for i, d in enumerate(tangent) if d) / 2
    assert (
        A * tangent == 0 * A * p0 and M * tangent == 0 * M * p0 and s.dot(tangent) == 1
    )

    def entropy_loss(p):
        return sum(float(t) * log(float(132 * t)) for t in p if t)

    drops = [entropy_loss(p0 + sign * step * tangent) for sign in (-1, 1)]
    assert min(drops) > 0
    return dict(
        owners=menu["owners"],
        manifests=st.MANIFESTS,
        fine_words=len(fine),
        agreement_bins=[sum(signs), len(signs) - sum(signs)],
        separate_bond_outcomes=M.rows,
        ranks_marginals_with_meters_with_agreement=ranks,
        tangent_dimension=len(fine) - ranks[0],
        sharp_agreement_range=[str(lo), str(hi)],
        ordinary_agreement=str(x0),
        matched_symmetric_step=str(step),
        entropy_loss_nats=[round(x, 12) for x in drops],
        first_derivative=0,
        second_derivative_along_this_witness=str(-132 * tangent.dot(tangent)),
    )
