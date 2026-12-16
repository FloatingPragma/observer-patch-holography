"""Reconstruct a signed current vector from the neutral port response and triangle work."""

from functools import lru_cache
from itertools import pairwise

import numpy as np

from model.executable_model import carrier
from .....reciprocal_seam.electric import swap_term
from ..dipole import clock, field
from ..dipole.return_path import PATHS, route, step

PHI = (1+np.sqrt(5))/2
TRIANGLES = carrier.cell().faces()
BOUNDARY = np.array([route((a, b, c, a)) for a, b, c in TRIANGLES])


def exact():
    """Columns r,s are integers with twice each unit axis equal to r + phi*s."""
    pts, edges = carrier.icosahedron_from_coordinates()
    take = carrier.isomorphism(clock.CELL_SEAMS, edges)
    x = pts[take]
    # Coordinates are either zero, ±1 or ±phi. Multiply the cross product by phi−1.
    u = np.where(abs(x) == 1, x, 0).astype(int)
    v = np.where(abs(x) > 1, np.sign(x), 0).astype(int)
    a, b = field.LEFT, field.RIGHT
    simple = np.cross(u[a], u[b])+np.cross(v[a], v[b])
    mixed = np.cross(v[a], u[b])+np.cross(u[a], v[b])+np.cross(v[a], v[b])
    integer = np.column_stack((mixed-simple, simple))
    return x/np.sqrt(2+PHI), integer


RAYS, LIFT = exact()
AXES = (LIFT[:, :3]+PHI*LIFT[:, 3:])/2
OTHER = (LIFT[:, :3]+(1-PHI)*LIFT[:, 3:])/2


def meter(rays):
    pairs = np.cross(rays[field.LEFT], rays[field.RIGHT])
    return pairs/np.linalg.norm(pairs, axis=1)[:, None]


def fitted():
    """The measured rows determine axes only up to the receiver's choice of frame."""
    axes = clock.measured().modes
    axes /= np.linalg.norm(axes, axis=1)[:, None]
    left, _, right = np.linalg.svd(axes.T @ RAYS)
    return meter(axes @ left @ right)


@lru_cache(maxsize=1)
def turns():
    """Keep the proper part of the full cell automorphism group."""
    rotations = []
    for perm in carrier.automorphisms(clock.CELL_SEAMS):
        turn = RAYS.T @ RAYS[list(perm)]/4
        if np.linalg.det(turn) > 0:
            rotations.append((perm, turn))
    return tuple(rotations)


def transport(past, initial):
    """Apply full swaps to one lower along a specified route, including every field write."""
    f = initial.copy()
    prices = []
    for a, b in pairwise(past):
        k, direction = step(a, b)
        stock = (5, 0) if direction == 1 else (0, 5)
        move = swap_term(*stock, int(3*f[k]))
        if (move.left, move.right, move.flux) != (*stock[::-1], 3*(f[k]+direction)):
            raise ArithmeticError("Stock transfer")
        prices.append((move.flux**2-9*int(f[k])**2)/18)
        f[k] += direction
    return f, prices


def probes(where, initial):
    """Return each voltage loop, including the tail from the actual terminal position."""
    readings = []
    positive = 0.
    for a, b, c in TRIANGLES:
        tail = PATHS[where, a][0]
        orders = (tail+(b, c)+tail[::-1], tail+(c, b)+tail[::-1])
        net = []
        for path in orders:
            after, outward = transport(path, initial)
            restored, back = transport(path[::-1], after)
            if not np.array_equal(initial, restored) or outward != [-x for x in back[::-1]]:
                raise ArithmeticError("Probe did not return")
            net.append(sum(outward))
            positive += sum(max(0, x) for x in outward+back)
        readings.append((net[0]-net[1])/2)
    return np.array(readings), positive


def decode(readings, axes=AXES):
    """Use only the twenty work contrasts and the calibrated cell."""
    coefficients = np.linalg.lstsq(BOUNDARY.T, axes, rcond=None)[0]
    return readings @ coefficients


def hidden(start):
    """Two distinct loops, opposite vector, nonzero squared field."""
    for k, row in enumerate(BOUNDARY):
        candidates = np.flatnonzero(np.all(BOUNDARY @ LIFT == -row @ LIFT, axis=1))
        if not len(candidates):
            continue
        j = int(candidates[0])
        walk = (start,)
        for i in (k, j):
            a, b, c = TRIANGLES[i]
            tail = PATHS[start, a][0]
            walk += tail[1:]+(b, c)+tail[::-1]
        return walk
    raise ArithmeticError("No matching signed loops")


if __name__ == "__main__":
    print(len(turns()), np.max(np.linalg.norm(fitted()-AXES, axis=1)))
    print(LIFT.T @ LIFT)
    print(BOUNDARY @ LIFT)
