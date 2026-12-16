"""Subdivide actual carrier triangles and test area compression on closed spheres."""

from itertools import combinations
from math import log, sqrt

import numpy as np

from model.executable_model.carrier import CELL_SEAMS
from model.executable_model.spherical_carrier import SphericalCarrier

from . import plate


def edge(x, y):
    return min(x, y), max(x, y)


def triangulate(level):
    """Two faces straddling (0,1) develop into a rhombus of side 2**level."""
    census = SphericalCarrier(level).census()
    width = census["base_edge_links"]
    triangles = [t for t in combinations(range(12), 3)
                 if all(e in CELL_SEAMS for e in combinations(t, 2))]
    coords = {0: (width, 0), 1: (0, width), 5: (0, 0), 7: (width, width)}
    count = 12
    for _ in range(level):
        refined, split = [], {}
        for x, y, z in triangles:
            sides = []
            for u, v in ((x, y), (y, z), (z, x)):
                key = edge(u, v)
                if key not in split:
                    split[key] = count
                    if u in coords and v in coords:
                        coords[count] = tuple((a+b)//2 for a, b in
                                              zip(coords[u], coords[v], strict=True))
                    count += 1
                sides.append(split[key])
            a, b, c = sides
            refined.extend(((x, a, c), (y, b, a), (z, c, b), (a, b, c)))
        triangles = refined
    links = sorted({edge(u, v) for t in triangles for u, v in combinations(t, 2)})
    if (len(triangles) != census["cells"] or len(links) != census["shared_gateways"]
            or count != census["triangulation_vertices"]
            or len(set(coords.values())) != (width+1)**2):
        raise ValueError("Check base triangulation and shared side count")
    return np.array(links), {point: k for k, point in coords.items()}


def build(level, patch=None, seed=None):
    """Keep the supplied signs. Other links are present or receive two ballots."""
    links, points = triangulate(level)
    i, j = links.T
    degree = np.bincount(np.r_[i, j])
    if not (sum(degree == 5) == 12 and np.all((degree == 5) | (degree == 6))):
        raise ValueError("Check exceptional areas")
    on = np.ones(len(i), dtype=bool)
    if seed is not None:
        ballots = np.random.default_rng(seed).integers(16, size=(len(i), 2))
        on = (ballots != 0).all(axis=1)
    if patch is not None:
        offset = (2**level)//2
        loc = {(x, y): points[x+offset, y+offset] for x, y in patch.points}
        keys = {tuple(pair): k for k, pair in enumerate(links)}
        for (u, v), sign in patch.status.items():
            on[keys[edge(loc[u], loc[v])]] = sign
    group = plate.groups(len(degree), links[~on])
    sixths = np.bincount(group, weights=degree)
    current = np.zeros((len(sixths), 2))
    if patch is not None:
        for face in patch.faces:
            ids = {group[loc[p]] for p in face}
            if len(ids) != 1 or sixths[ids.pop()] != 6*len(face):
                raise ValueError("A measured face changed")
        for k, (u, v) in enumerate(patch.gates):
            current[group[loc[u]], k] += 1
            current[group[loc[v]], k] -= 1
    return plate.Sheet(plate.matrix(group, i, j), sixths/6, current, group, i, j)


def mean_bound(level):
    """Upper bound on the mean vacuum exponent per potential edge."""
    width = SphericalCarrier(level).census()["base_edge_links"]
    first = 9*sqrt(50*width**3/4)
    other = 10*sqrt(2)*(width+1)*(2*width+1+log(width))/2
    return (first+other)/(60*sqrt(3)*width**2)
