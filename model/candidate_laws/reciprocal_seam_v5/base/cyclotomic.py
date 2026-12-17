"""Port turns of the five-level code in exact arithmetic over the sixtieth cyclotomic field."""

from functools import reduce

import sympy as sp
from sympy.polys.matrices import DomainMatrix

from .cell import oriented_cell_frames
from .electric import CHARGE_THIRDS

# z = exp(2 pi i / 60) in the registered complex embedding.
_Z = sp.Symbol("z")
FIELD = sp.QQ.algebraic_field((sp.Poly(sp.cyclotomic_poly(60, _Z), _Z), _Z))
Z = FIELD.unit
I = Z**15
ROOT = 1 + 2 * (Z**12 + Z**-12)
HALF = FIELD(1) / 2
PAULI = (sp.Matrix([[0, 1], [1, 0]]), sp.Matrix([[0, -sp.I], [sp.I, 0]]), sp.diag(1, -1))


def identity(n):
    return DomainMatrix.eye(n, FIELD).to_dense()


def matrix(rows):
    return DomainMatrix(
        [[FIELD.convert(x) for x in row] for row in rows], (len(rows), len(rows[0])), FIELD
    )


def constant_matrix(symbolic):
    return matrix(
        [[FIELD(sp.re(x)) + I * FIELD(sp.im(x)) for x in row] for row in symbolic.tolist()]
    )


def trace(operator):
    return sum(operator.diagonal(), FIELD.zero)


def direct_sum(colour, weak):
    return matrix(
        [row + [0, 0] for row in colour.to_list()] + [[0, 0, 0] + row for row in weak.to_list()]
    )


def turns():
    """Both rank-one projectors of every port, and the port opposite to it."""
    colour, weak = oriented_cell_frames()
    vectors = []
    for frame, norm in ((colour, (Z**12 - Z**-12) / I), (weak, (Z**6 - Z**-6) / I)):
        algebraic = []
        for p in range(12):
            entries = [sp.expand(value) for value in frame[:, p]]
            vector = [
                FIELD(value.coeff(sp.sqrt(5))) * ROOT + FIELD(value.subs(sp.sqrt(5), 0))
                for value in entries
            ]
            if sum(x * x for x in vector) != norm * norm:
                raise ValueError("Cyclotomic frame normalization differs")
            algebraic.append([x / norm for x in vector])
        vectors.append(algebraic)
    projectors = []
    for v, w in zip(*vectors, strict=True):
        x, y, z = v
        cross = matrix([[0, -z, y], [z, 0, -x], [-y, x, 0]])
        outer = matrix([[a * b for b in v] for a in v])
        p = (identity(3) - outer - cross.scalarmul(I)).scalarmul(HALF)
        spin = [constant_matrix(m).scalarmul(a) for a, m in zip(w, PAULI, strict=True)]
        q = reduce(lambda a, b: a + b, spin, identity(2)).scalarmul(HALF)
        if p * p != p or q * q != q or trace(p) != FIELD.one or trace(q) != FIELD.one:
            raise ValueError("Port generators must be rank-one projectors")
        projectors.append((p, q))
    opposite = [vectors[0].index([-x for x in v]) for v in vectors[0]]
    return projectors, opposite


def pulse(projectors, exponent):
    """The turn exp(i theta H) for theta = 2 pi exponent / 60."""
    p, q = projectors
    return direct_sum(
        identity(3) + p.scalarmul(Z**exponent - 1), identity(2) + q.scalarmul(Z**-exponent - 1)
    )


def zero_flux(operator):
    """Keep the entries that leave the charge of the stock unchanged."""
    charges = CHARGE_THIRDS[1:6]
    return matrix(
        [
            [x if charges[k] == charges[i] else FIELD.zero for i, x in enumerate(row)]
            for k, row in enumerate(operator.to_list())
        ]
    )
