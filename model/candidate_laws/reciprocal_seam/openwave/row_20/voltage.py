"""Unit-seam Green voltage on a connected component, with one reference station."""

from fractions import Fraction
from math import lcm

import sympy as sp
from sympy.polys.matrices import DomainMatrix


def grounded_potential(graph, ground, charge):
    """Solve the unit-weight graph Poisson equation for a balanced rational charge."""
    if ground not in graph or not charge.keys() <= set(graph) or sum(charge.values()) != 0:
        raise ValueError("A grounded voltage requires balanced charges on the component")
    sites = sorted(set(graph) - {ground})
    if not sites:
        return {ground: Fraction()}
    index = {p: i for i, p in enumerate(sites)}
    n = len(sites)
    rows = {i: {i: sp.ZZ(graph.degree(p)), **{index[q]: -sp.ZZ.one for q in graph[p] if q != ground}}
            for i, p in enumerate(sites)}
    laplacian = DomainMatrix(rows, (n, n), sp.ZZ)
    scale = lcm(*(Fraction(q).denominator for q in charge.values()))
    injection = {index[p]: {0: sp.ZZ(int(value * scale))} for p, value in charge.items() if p != ground and value}
    rhs = DomainMatrix(injection, (n, 1), sp.ZZ)
    solution, denominator = laplacian.solve_den(rhs, method="rref")
    entries = solution.to_dok()
    phi = {p: Fraction(int(entries.get((i, 0), 0)), scale * int(denominator)) for p, i in index.items()}
    phi[ground] = Fraction()
    for p in graph:
        if sum(phi[p] - phi[q] for q in graph[p]) != charge.get(p, 0):
            raise ValueError("Solved voltage fails exact current balance")
    return phi


def calibrate(graph, start, end):
    """Calibrate a two-terminal voltage reader with a unit source and sink."""
    if start == end:
        raise ValueError("The voltage reader requires distinct stations")
    return grounded_potential(graph, end, {start: 1, end: -1})
