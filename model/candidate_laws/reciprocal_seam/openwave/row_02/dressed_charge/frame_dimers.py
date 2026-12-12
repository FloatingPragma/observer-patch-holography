"""Rotate a single charged stock over 30 dimers and reopen its 66-site path."""

import argparse
from functools import cache
from math import sqrt
from operator import index

import numpy as np
from scipy.linalg import expm

from ....electric import swap_term
from . import native_arm as native

ACTIVE = slice(2, 62)
SITES = np.arange(66)
SLOTS = np.arange(30)
SHIFT = np.eye(30, k=1)


def require(ok, message):
    if not ok:
        raise ValueError(message)


@cache
def catalog():
    """Replay the charge on every site and check both orientations of every hop."""
    edges, _, start, _, _ = native.plan(vacancies=True)
    path, _ = native.source()
    launch = native.launches(vacancies=True)[0]
    labels, flux = launch.labels.copy(), launch.flux.copy()
    costs = []
    for k, x in enumerate(path):
        require(labels[x] == native.L and flux == native.cuts(edges, start, labels), "cut error")
        costs.append(sum(f*f for f in flux.values()))
        if k+1 < len(path):
            y = path[k+1]
            t = swap_term(labels[x], labels[y], flux[x, y])
            require((t.left, t.right, t.flux) == (0, native.L, flux[x, y]+3), "wrong stock")
            back = swap_term(t.right, t.left, -t.flux)
            require((back.left, back.right, back.flux) == (0, native.L, -flux[x, y]), "reverse")
            labels[x], labels[y], flux[x, y] = t.left, t.right, t.flux
    require(costs == [238, 235]*33, "changed field exposure")
    return np.array(costs)


def transfer(permutation):
    """Fixed-duration odd-even sort. The permutation maps source slot to destination."""
    desired = np.array([index(i) for i in permutation])
    require(np.array_equal(np.sort(desired), SLOTS), "expected a slot permutation")
    costs = catalog()
    orders = desired.copy()
    positions = SITES[ACTIVE].copy()
    total = np.zeros_like(positions)
    for layer in range(30):
        left = np.arange(layer % 2, 29, 2)
        left = left[orders[left] > orders[left+1]]
        orders[left], orders[left+1] = orders[left+1], orders[left]
        # All idle pairs swap on each comparison. Crossing pairs alternate
        # their interior exchanges with the shared seam after an initial hold.
        first = 2+2*left
        four = first[:, None]+np.arange(4)
        for step in (0, 1, 2, 1, 2, 1):
            motion = SITES.copy()
            motion[ACTIVE] ^= 1
            if step != 1:
                motion[four] = four
            if step == 2:
                motion[first+1], motion[first+2] = first+2, first+1
            positions = motion[positions]
            total += costs[positions]
    require(np.array_equal(orders, SLOTS) and np.all(total == 42570), "unbalanced permutation")
    dest = 2+2*desired[:, None]+np.arange(2)
    require(np.array_equal(positions.reshape(30, 2), dest), "missed physical route")
    return dict(steps=180, squares=int(total[0]), dest=tuple(map(int, desired)))


def projected_shift():
    """Reconstruct the norm bound with Gaussian integer coefficients."""
    from . import frame_turns as frame

    p = frame.projector()
    a = frame.matrices()[frame.group().turns].sum(axis=0)
    eye = np.eye(30)
    common = (a+3*eye) @ (a-2*eye)
    b = common @ (5*a+60*eye)
    c = -common @ (3*a+24*eye)
    np.testing.assert_allclose((b+sqrt(5)*c)/1800, p, atol=1e-12)

    def form(x, y):
        return np.sum(x[1:, 1:]*y[:-1, :-1].T)

    require(form(b, b)+5*form(c, c) == 327600 and form(b, c)+form(c, b) == 32400,
            "changed frame overlap")
    bound = (91+9*sqrt(5))/900
    np.testing.assert_allclose(np.linalg.norm(p @ SHIFT @ p)**2, bound, atol=1e-12)
    return bound


def loss_floor():
    """Ordinary loss of the selected frame after one comparison at unit gain."""
    sinc = 1-1/(6*72**2)
    first = sinc*sqrt(1-projected_shift())/6
    return (first-1/36-1/162)**2


def generator(opened, contrast=False):
    """The simultaneous release on the whole path, omitting a common scalar."""
    starts = range(65) if opened else range(2, 62, 2)
    h = np.diag((catalog()-236.5)/36)
    for j in starts:
        h[j:j+2, j:j+2] += [[.5, -.5], [-.5, .5]]
        if contrast:
            h[j:j+2, j:j+2] += 8*np.eye(2)
    return h


def readout(slot, opened, contrast=False, phase=1j):
    """All 66 final positions enter the displacement. The frame accepts either parity."""
    from . import frame_turns as frame

    p = frame.projector()
    ray = p[:, slot]*sqrt(15)
    state = np.zeros(66, complex)
    state[ACTIVE] = np.kron(ray, [1, phase])/sqrt(1+abs(phase)**2)
    h = generator(opened, contrast)
    current = 1j*h*(SITES[None, :]-SITES[:, None])
    out = expm(-1j*h/3) @ state
    positions = abs(out)**2
    displacement = SITES @ (positions-abs(state)**2)
    kept = np.linalg.norm(p @ out[ACTIVE].reshape(30, 2))**2
    return dict(current=float(np.vdot(state, current @ state).real), drift=float(displacement),
                loss=float(1-kept), tail=float(1-positions[ACTIVE].sum()))


def report():
    from . import frame_turns as frame

    for permutation in frame.group().dest:
        transfer(permutation)
    print("All 120 routes passed. Open loss floor", loss_floor())
    for slot in (4, 16):
        for opened in (False, True):
            print("Slot", slot, "opened", opened, readout(slot, opened))


if __name__ == "__main__":
    argparse.ArgumentParser(description=__doc__).parse_args()
    report()
