"""Identify disjoint physical guide contacts and compute their killed-walk responses."""
from functools import cache
import math

import numpy as np

from model.executable_model.carrier import CELL_SEAMS, federation
from ..comparison_green.instrument import one_contact


@cache
def cell_route(start, finish):
    edges = set(CELL_SEAMS)

    def extend(word):
        if word[-1] == finish:
            return word if len(word) == 12 else ()
        for v in range(12):
            if v in word or tuple(sorted((v, word[-1]))) not in edges:
                continue
            if v == finish and len(word) != 11:
                continue
            result = extend((*word, v))
            if result:
                return result
        return ()

    return extend((start,))


def make_guides(level):
    board = federation(level)
    gates, neighbors = {}, {c: [] for c in range(board.cells)}
    for a, b in board.external:
        ca, cb = a // 12, b // 12
        gates[ca, cb], gates[cb, ca] = a % 12, b % 12
        neighbors[ca].append(cb)
        neighbors[cb].append(ca)
    m = 5 * 2**level
    used = set()

    def extend(cells):
        if len(cells) == m:
            return cells
        for c in sorted(neighbors[cells[-1]]):
            if c not in used and c not in cells:
                result = extend((*cells, c))
                if result:
                    return result
        return ()

    guides = []
    while len(guides) < 3:
        cells = next((path for c in range(board.cells) if c not in used and (path := extend((c,)))), ())
        if not cells:
            raise ValueError("no remaining disjoint guide")
        used.update(cells)
        guide = []
        for i, owner in enumerate(cells):
            entry = gates[owner, cells[i-1]] if i else None
            end = gates[owner, cells[i+1]] if i+1 < m else None
            if entry is None:
                entry = next(j for j in range(12) if j != end)
            if end is None:
                end = next(j for j in range(12) if j != entry)
            route = cell_route(entry, end)
            if len(route) != 12:
                raise ValueError("incomplete internal guide")
            guide.extend(12*owner+j for j in route)
        guides.append(guide[:-1])
    links = set(board.seams)
    flat = [v for guide in guides for v in guide]
    if len(set(flat)) != len(flat) or any(tuple(sorted((a, b))) not in links
                                         for guide in guides for a, b in zip(guide, guide[1:])):
        raise ValueError("nonlocal or overlapping guide contact")
    return guides


def displacement_probability():
    tables = {}
    for tags in ((1, 0), (0, 1)):
        dest = 2*tags[1]+tags[0]
        name = "".join(map(str, tags))
        for mode in ("retained", "delivered"):
            data = one_contact((0, 1), *tags, mode)
            tables[name, mode] = float(data[:, dest].sum())
    values = [v for (name, mode), v in tables.items() if mode == "retained"]
    np.testing.assert_allclose(values, .5, rtol=0, atol=1e-14)
    np.testing.assert_allclose([v for (n, m), v in tables.items() if m == "delivered"], 0, atol=1e-14)
    return sum(values)/len(values)/6, {"/".join(k): v for k, v in tables.items()}


def green(half, d, a, b):
    """Unit injection: transverse sine modes and the exact tridiagonal Dirichlet inverse."""
    k = math.pi*np.arange(1, 2*half)/(2*half)
    transverse = np.zeros((1,)*(len(a)-1))
    weight = np.ones_like(transverse)
    for axis in range(1, len(a)):
        shape = [1]*(len(a)-1)
        shape[axis-1] = len(k)
        angles = k.reshape(shape)
        transverse = transverse + 4*np.sin(angles/2)**2
        weight = weight * np.sin(angles*(a[axis]+half))*np.sin(angles*(b[axis]+half))/half
    gamma = 2*np.arcsinh(np.sqrt(transverse)/2)
    i, j = sorted((a[0]+half, b[0]+half))
    inverse = (np.exp(-(j-i)*gamma)*(-np.expm1(-2*i*gamma))*
               (-np.expm1(-2*(2*half-j)*gamma)) /
               (2*np.sinh(gamma)*(-np.expm1(-4*half*gamma))))
    return float(np.sum(weight*inverse)/d)


def finite_age_field(half, d, targets):
    """Independent sum of forward Markov powers from a central source, with a tail bound."""
    angles = math.pi*np.arange(1, 2*half, 2)/(2*half)
    root = 4*np.sin(angles/2)**2
    dim = len(targets[0])
    eigen = np.zeros((1,)*dim)
    for i in range(dim):
        shape = [1]*dim
        shape[i] = len(root)
        eigen = eigen+d*root.reshape(shape)
    reach = math.ceil(48/eigen.min())
    rho = 1-eigen.min()
    weights = (1-np.power(1-eigen, reach))/eigen
    fields = []
    for point in targets:
        response = weights
        for coordinate in point:
            response = np.tensordot(np.cos(angles*coordinate)/half, response, axes=(0, 0))
        fields.append(float(response))
    return fields, int(reach), float(rho**reach/(1-rho))
