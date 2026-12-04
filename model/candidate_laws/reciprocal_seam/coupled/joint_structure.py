"""Exact held-stock responses for the enrolled signed charts."""

from functools import reduce

import numpy as np
import sympy as sp
from sympy.polys.matrices import DomainMatrix

from model.experiments.joined_seam.current_epoch import PAULI, oriented_cell_frames, probe_blades
from ..electric import CHARGE_THIRDS
from .spin_test.native import NUMERIC_OFFSET, PROBABILITIES

# z = exp(2 pi i / 60) in the registered complex embedding.
_Z = sp.Symbol("z")
FIELD = sp.QQ.algebraic_field((sp.Poly(sp.cyclotomic_poly(60, _Z), _Z), _Z))
Z = FIELD.unit
I = Z**15
ROOT = 1 + 2 * (Z**12 + Z**-12)
HALF = FIELD(1) / 2
CHARGES = CHARGE_THIRDS[1:6]
PHI = (1 + ROOT) / 2
INV_ROOT = FIELD.one / ROOT
BLIND = {
    "raw": [
        [-1, -INV_ROOT, INV_ROOT, 1, 0, 0, 0, 0, 0, 0, 0, 0],
        [2, 1 + INV_ROOT, 1 - INV_ROOT, 0, 1, 1, 1, 1, 1, 1, 1, 1],
    ],
    "corrected": [
        [-1, PHI-1, 1-PHI, 1, 0, PHI-1, 1-PHI, 0, 0, -1, 1, 0],
        [0, PHI, -PHI, 0, 1, -PHI, PHI, -1, -1, 0, 0, 1],
    ],
}


def matrix(rows):
    return DomainMatrix([[FIELD.convert(x) for x in row] for row in rows], (len(rows), len(rows[0])), FIELD)


def constant_matrix(symbolic):
    return matrix([[FIELD(sp.re(x)) + I * FIELD(sp.im(x)) for x in row] for row in symbolic.tolist()])


def trace(operator):
    return sum(operator.diagonal(), FIELD.zero)


def turns():
    colour, weak = oriented_cell_frames()
    vectors = []
    for frame, norm in ((colour, (Z**12 - Z**-12) / I), (weak, (Z**6 - Z**-6) / I)):
        algebraic = []
        for p in range(12):
            entries = [sp.expand(value) for value in frame[:, p]]
            vector = [FIELD(value.coeff(sp.sqrt(5))) * ROOT
                      + FIELD(value.subs(sp.sqrt(5), 0)) for value in entries]
            if sum(x*x for x in vector) != norm*norm:
                raise ValueError("Cyclotomic frame normalization differs")
            algebraic.append([x / norm for x in vector])
        vectors.append(algebraic)
    generators = []
    for v, w in zip(*vectors, strict=True):
        x, y, z = v
        cross = matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])
        col = (DomainMatrix.eye(3, FIELD).to_dense() - matrix([[a*b for b in v] for a in v])
               - cross.scalarmul(I)).scalarmul(HALF)
        weak = (DomainMatrix.eye(2, FIELD).to_dense()
                + sum((constant_matrix(pauli).scalarmul(a) for a, pauli in zip(w, PAULI, strict=True)),
                      DomainMatrix.zeros((2, 2), FIELD).to_dense())).scalarmul(HALF)
        if col * col != col or weak * weak != weak or trace(col) != FIELD.one or trace(weak) != FIELD.one:
            raise ValueError("Native generators must be rank-one projectors")
        generators.append((col, weak))
    generator_rows = [direct_sum(p, -q).to_list() for p, q in generators]
    if matrix([[x for row in rows for x in row] for rows in generator_rows]).rank() != 12:
        raise ValueError("The exact registered generator coordinates are dependent")
    opposite = [vectors[0].index([-x for x in v]) for v in vectors[0]]
    return generators, opposite


def direct_sum(colour, weak):
    return matrix([row + [0, 0] for row in colour.to_list()]
                  + [[0, 0, 0] + row for row in weak.to_list()])


def pulse(projectors, exponent):
    col, weak = projectors
    colour = DomainMatrix.eye(3, FIELD).to_dense() + col.scalarmul(Z**exponent - 1)
    doublet = DomainMatrix.eye(2, FIELD).to_dense() + weak.scalarmul(Z**-exponent - 1)
    return direct_sum(colour, doublet)


def chain(factors):
    return reduce(lambda earlier, later: later * earlier, factors, DomainMatrix.eye(5, FIELD).to_dense())


def chart_pair(index, entries, generators, opposite):
    entry = entries[index // 2]
    word = min(entry["vertex_generator_words"], key=lambda w: (len(w), w))
    steps = [(port, exponent) for p in word for port, exponent in ((p, 12), (opposite[p], -12))]
    chart = chain(pulse(generators[p], e) for p, e in steps)
    inverse = chain(pulse(generators[p], -e) for p, e in reversed(steps))
    permutation = tuple(entry["map"])
    if index % 2:
        chart, inverse = inverse, chart
        permutation = tuple(permutation.index(p) for p in range(12))
    return chart, inverse, permutation


def zero_flux(operator):
    return matrix([[entry if CHARGES[k] == CHARGES[i] else FIELD.zero
                    for i, entry in enumerate(row)] for k, row in enumerate(operator.to_list())])


def held_plus(operator, adjoint, blades, trace_flux=True):
    # Only the zero-change field sector has overlap with the identity Choi vector.
    if trace_flux:
        operator, adjoint = zero_flux(operator), zero_flux(adjoint)
    total, conjugate = trace(operator), trace(adjoint)
    return [HALF + (conjugate * trace(blade * operator) - total * trace(blade * adjoint)) / (50 * I)
            for blade in blades]


def panels(charts, entries, trace_flux=True, verify_transport=True):
    generators, opposite = turns()
    blades = [constant_matrix(blade) for _, blade in probe_blades()]
    signs = [pulse(g, e) for g in generators for e in (5, -5)]
    out = {}
    permutations = {}
    for c in charts:
        chart, inverse, permutation = chart_pair(c, entries, generators, opposite)
        if verify_transport and any(chart * signs[2*p+s] * inverse != signs[2*q+s]
                                    for p, q in enumerate(permutation) for s in (0, 1)):
            raise ValueError("Signed chart fails exact pulse transport")
        permutations[c] = permutation
        for arm in range(2):
            settings = []
            for t, turn in enumerate(signs):
                reverse = signs[t ^ 1]
                raw, raw_adjoint = turn * chart, inverse * reverse
                pair = (inverse * raw, raw_adjoint * chart) if arm else (raw, raw_adjoint)
                settings.append(held_plus(*pair, blades, trace_flux=trace_flux))
            out[c, arm] = matrix(settings)
    return out, permutations


def signed(probabilities):
    return probabilities.extract(range(0, 24, 2), range(24)) - probabilities.extract(range(1, 24, 2), range(24))


def decimal_matrix(matrix):
    # Reporting diagnostics only. The exact rank and nullspace use FIELD.
    coefficients = np.array([complex(np.exp(2j * np.pi * j / 60)) for j in range(16)])
    return np.array([[sum(float(v) * coefficients[j] for j, v in enumerate(reversed(x.to_list()))).real
                      for x in row] for row in matrix.to_list()])


def table_probabilities(table):
    return np.frombuffer(table, "<f8", count=PROBABILITIES, offset=NUMERIC_OFFSET).reshape(120, 157, 24, 2)


def exact_structure(charts, entries, table):
    probabilities, permutations = panels(charts, entries)
    archived = table_probabilities(table)
    if any(permutation != tuple(table[NUMERIC_OFFSET - 1440 + 12*c:NUMERIC_OFFSET - 1440 + 12*(c+1)])
           for c, permutation in permutations.items()):
        raise ValueError("Exact chart transport differs from the native header")
    error = 0.
    responses = {}
    for (c, a), panel in probabilities.items():
        expected = archived[c, 1:25, :, a].copy()
        # The production outcome probability for these two flux-changing blades is 1/2.
        if any(x != HALF for row in panel.extract(range(24), (22, 23)).to_list() for x in row):
            raise ValueError("Flux-changing blade retained held-reference interference")
        expected[:, 22:] = .5
        error = max(error, float(np.max(np.abs(decimal_matrix(panel) - expected))))
        responses[c, a] = signed(panel)
    if error > 5e-12:
        raise ValueError("Exact reconstruction differs from the production probabilities")
    raw, corrected = (responses[charts[0], a].hstack(*(responses[c, a] for c in charts[1:])) for a in range(2))
    if responses[charts[0], 1] != responses[charts[1], 1]:
        raise ValueError("The two corrected orientations must have the same exact response")
    kernels, witnesses = {}, {}
    for name, response, other in (("raw", raw, corrected), ("corrected", corrected, raw)):
        kernel = matrix(BLIND[name])
        if kernel.rank() != 2 or not (kernel * response).is_zero_matrix or response.rank() != 10:
            raise ValueError(f"{name} exact rank or blind directions differ")
        readings = kernel * other
        _, witness = readings.rref()
        if len(witness) != 2 or readings.extract(range(2), witness).det() == FIELD.zero:
            raise ValueError(f"{name} blind directions are not separated by the other arm")
        kernels[name] = kernel
        witnesses[name] = [{"chart": charts[column // 24], "blade": column % 24} for column in witness]
    ranks = {"raw": 10, "corrected": 10, "joint": 12}
    if responses[charts[0], 1].rank() != 10:
        raise ValueError("Unexpected one-chart corrected rank")
    ranks["chart_30_corrected"] = 10
    corrected_blind_on_chart_30 = kernels["corrected"] * responses[charts[0], 0]
    if corrected_blind_on_chart_30.rank() != 2:
        raise ValueError("Chart 30 alone does not supply the joint acquisition menu")
    ranks["chart_30_joint"] = 12
    numerical = np.concatenate([decimal_matrix(responses[c, a]) for c in charts for a in range(2)], axis=1)
    return {"ranks": ranks, "maximum_probability_difference": error,
            "chart_permutations": permutations, "opposite_arm_witness_settings": witnesses}, numerical, kernels
