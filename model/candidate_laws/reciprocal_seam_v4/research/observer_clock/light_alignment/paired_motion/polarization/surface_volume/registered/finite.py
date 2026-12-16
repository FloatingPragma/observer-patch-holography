"""Operate the finite two-booking instrument with every attempted leg retained."""

import json

import numpy as np
from scipy.special import jv
from scipy.sparse import bmat, diags

from .... import survey
from ....bulk import repeat
from ... import transport
from ...fixed_fork import fork
from ..frames import forecast as frames
from ..frames import routing
from ..matching import bands
from . import crossing, sites


def pair_bank(pattern, axis, L, grouped, active=True):
    """Two adjacent cells. Close all other exits for the small experiment."""
    n = L**3
    coords = np.array([np.zeros(3, dtype=int), np.eye(3, dtype=int)[axis]])
    x = sites.direct_sites(L, coords, grouped)
    size = len(x)
    origin = np.arange(size)
    low = x.min(axis=0)-2
    shape = x.max(axis=0)-low+3

    def labels(a):
        return np.ravel_multi_index((a-low).T, shape)

    code = labels(x)
    order = np.argsort(code)
    targets = []
    for step in pattern.directions:
        needed = labels(x+step)
        rows = order[np.searchsorted(code[order], needed) % size]
        real = code[rows] == needed
        if not active:
            real &= (rows < size//2) == (origin < size//2)
        targets.append(np.where(real, rows, origin+size))
    pos = ((x+.5)/n-.5-coords[1]/2) @ repeat.BASIS
    ports = transport.Ports(origin, pos, pattern.steps, pattern.rate, np.stack(targets, axis=1))
    residues = (x @ bands.partner(L)-sites.origin(L)) % n
    return routing.build(ports), residues


def generator(bank, residues, reduced):
    q = frames.reduced(bank) if reduced else bank.ports.operator()
    diagonal = fork.supply.price(fork.partition())[1]*(residues == 0)
    price = diags(np.tile(diagonal, q.shape[0]//len(residues)))
    return bmat([[-price, q.conj().T], [q, price]], format="csr")


def inputs(bank, first, reduced):
    """First tag on B in the first frame. Keep the two spin components separate."""
    size = bank.size
    if not reduced:
        result = np.zeros(4*size)
        result[2*size:2*size+len(first)] = first
        return result
    _, bits = frames.characters(bank)
    tag = []
    for row in bits:
        u = np.eye(2)
        for flag, sigma in zip(row, transport.AXES, strict=True):
            if flag:
                u = u @ sigma
        tag.append(u.conj().T[:, 0])
    parts = np.einsum("ab,j->ajb", np.asarray(tag), first).reshape(size, 2)/np.sqrt(8)
    return np.vstack((np.zeros_like(parts), parts))


def transfer(h, bound, source, receiver, time):
    """Chebyshev sum of the signed receiver amplitude."""
    arg = time*bound
    stop = int(np.ceil(2*arg))+32
    old = source
    now = (h @ old)/bound
    total = jv(0, arg)*np.vdot(receiver, old)
    for k in range(1, stop+1):
        total += 2*(-1j)**k*jv(k, arg)*np.vdot(receiver, now)
        old, now = now, (2/bound)*(h @ now)-old
    return np.array([total.real, total.imag])


def small(pattern, face, axis, L, grouped):
    bank, residues = pair_bank(pattern, axis, L, grouped)
    n = L**3
    pos = bank.ports.positions
    steps = bank.original.targets
    cross = int(np.sum((steps[:n**3] >= n**3) & (steps[:n**3] < 2*n**3)))
    v = face["speed"]*face["normal"]/2
    mask = [np.linalg.norm(pos+y, axis=1) <= face["speed"]*crossing.RADII[axis] for y in (v, -v)]
    # Only use cells in the intended departure and arrival bookings.
    mask[0][n**3:] = False
    mask[1][:n**3] = False
    counts = [int(sum(x)) for x in mask]
    result = dict(reports=face["open"], open_steps=cross, samples=counts)
    if min(counts) == 0:
        return result
    vectors = [inputs(bank, x/np.linalg.norm(x), True) for x in mask]
    h = generator(bank, residues, True)
    bound = pattern.rate.sum()+fork.supply.price(fork.partition())[1]
    result["transfer"] = transfer(h, bound, *vectors, n*crossing.TIMES[axis])
    return result


def run():
    data = survey.recover()
    pattern, _ = repeat.recover(data, False)
    faces = crossing.faces(data, False)
    trials = {}
    for L in (2, 3):
        trials[L] = {key: [small(pattern, face, i, L, grouped)
                           for i, face in enumerate(faces)]
                     for key, grouped in (("digits", True), ("box", False))}
    return dict(manifest=survey.screen_inputs.MANIFEST,
                extract=survey.screen_inputs.EXTRACT, contacts=survey.screen_patch.PIN,
                homes=data.homes, trials=trials)


if __name__ == "__main__":
    print(json.dumps(run(), allow_nan=False, default=lambda x: np.asarray(x).tolist()))
