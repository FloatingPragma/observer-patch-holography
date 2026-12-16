"""Integer certificates for exact returns of the charged port report."""

from itertools import permutations
from math import prod

import numpy as np

from ..dipole import field
from ..dipole.return_path import PATHS, route
from .axes import BOUNDARY, LIFT

FACES = BOUNDARY @ LIFT
BASIS = FACES[:6]


def det(a):
    """Integer determinant. Only used on six rows."""
    return sum((-1)**sum(i > j for k, i in enumerate(p) for j in p[k+1:])
               *prod(int(a[i, j]) for i, j in enumerate(p))
               for p in permutations(range(len(a))))


def certify():
    # A full basis of the integral cycle group consists of fundamental loops.
    paths = np.array([route(PATHS[0, i][0]) for i in range(12)])
    loops = np.eye(30, dtype=int)+field.INCIDENCE.T.astype(int) @ paths
    # For paths with a common tree, subtracting the endpoint paths fixes the boundary.
    if np.any(loops @ field.INCIDENCE.T) or np.any(field.INCIDENCE @ LIFT):
        raise ArithmeticError("Cycle or divergence mismatch")
    if det(BASIS) != -512:
        raise ArithmeticError("Lattice index")
    adj = np.rint(512*np.linalg.inv(BASIS)).astype(int)
    if not np.array_equal(BASIS @ adj, 512*np.eye(6, dtype=int)):
        raise ArithmeticError("Inverse")
    # Integer combinations of the face basis include all closed walks.
    if np.any((loops @ LIFT @ adj) % 512):
        raise ArithmeticError("Missed winding")
    classes = (paths @ LIFT @ adj) % 512
    if len(set(map(tuple, classes))) != 12:
        raise ArithmeticError("An exact return can change port")
    gram = np.kron(np.array([[24, -8], [-8, 16]]), np.eye(3, dtype=int))
    if not np.array_equal(LIFT.T @ LIFT, gram):
        raise ArithmeticError("Covariance")
    return classes


def first_returns(steps):
    """Tiny independent recurrence with integer weights out of 60 at each attempt."""
    states = {(0, (0,)*6): 1}
    answers = []
    for _ in range(steps):
        following = {}
        for (port, key), weight in states.items():
            dest = port, key
            following[dest] = following.get(dest, 0)+55*weight
            for edge in np.flatnonzero(field.INCIDENCE[port]):
                a, b = field.EDGES[edge]
                offset = int(field.INCIDENCE[port, edge])*LIFT[edge]
                dest = int(a+b-port), tuple(key+offset)
                following[dest] = following.get(dest, 0)+weight
        states = following
        answers.append(states[0, (0,)*6])
    return answers
