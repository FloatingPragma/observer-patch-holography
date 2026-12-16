"""Record the direction signs at missed transfers. Real legs are unchanged."""

from dataclasses import dataclass
from itertools import product

import numpy as np
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components

from ... import transport
from ...rotated_chart import chart


def signs(count):
    if count == 2:
        return np.array([[1, 1, 1], [-1, -1, -1]])
    if count == 4:
        return np.array([(a, a, b) for a, b in product((1, -1), repeat=2)])
    if count == 8:
        return np.array(list(product((1, -1), repeat=3)))
    raise ValueError("Check sign inventory")


@dataclass
class Bank:
    original: transport.Ports
    frames: np.ndarray
    ports: transport.Ports
    normal: np.ndarray
    mirrors: np.ndarray

    @property
    def size(self):
        return len(self.ports.targets)

    def column(self, v, tag=(1., 0.)):
        return np.kron(tag, np.tile(v, len(self.frames)))/np.sqrt(len(self.frames))

    def census(self):
        n = len(self.original.reports)
        target = self.ports.targets
        steps = np.arange(self.size)
        edges = coo_matrix((np.ones(target.size, np.int8),
                            (np.repeat(steps, target.shape[1]), target.ravel())),
                           shape=(self.size, self.size)).tocsr()
        groups = connected_components(edges, directed=False, return_labels=False)
        real = target//n == steps[:, None]//n
        missed = ~real
        if not np.all((target % n == steps[:, None] % n) == missed):
            raise ValueError("A reflection moved the report")
        return dict(frames=len(self.frames), components=int(groups),
                    real=int(real.sum()), missed=int(missed.sum()),
                    mirrored=int(self.mirrors.sum())*len(self.frames),
                    normal=np.bincount(self.normal+1, minlength=4))

    def symmetry(self, rotation, image):
        """Map the report and frame together. A missing image rejects this turn."""
        lookup = {tuple(s): j for j, s in enumerate(self.frames)}
        moved = self.frames @ abs(rotation).T
        if not all(tuple(row) in lookup for row in moved):
            return None
        order = np.array([lookup[tuple(s)] for s in moved])
        return (order[:, None]*len(image)+image).ravel()


def direction_map(ports, frame):
    mapped = ports.directions*frame
    dist = np.linalg.norm(mapped[:, None]-ports.directions[None], axis=-1)
    perm = np.argmin(dist, axis=1)
    if dist.min(axis=1).max() > 1e-12 or not np.array_equal(ports.weights[perm], ports.weights):
        raise ValueError("Motion and prices need a common frame")
    return perm


def rule(ports, missing, count):
    frames = signs(count)
    outward = missing @ (ports.weights[:, None]*ports.directions)
    # Integer step coordinates and multiplicities give exact ties.
    scales = np.array([np.sqrt(3), 1., 1.])/2
    exact = outward/scales/ports.weights.min()
    coeff = np.rint(exact).astype(int)
    np.testing.assert_allclose(exact, coeff, rtol=0, atol=1e-10)
    norm = coeff**2*np.array([3, 1, 1])
    ties = (norm == norm.max(axis=1)[:, None]).sum(axis=1) != 1
    axis = np.where(ties, -1, norm.argmax(axis=1))

    lookup = {tuple(f): i for i, f in enumerate(frames)}
    reflection = np.full(missing.shape, lookup[(-1, -1, -1)], dtype=int)
    mirrored = np.zeros_like(missing)
    for k in range(3):
        flip = np.ones(3, dtype=int)
        flip[k] = -1
        if tuple(flip) not in lookup:
            continue
        counterpart = direction_map(ports, -flip)
        valid = (axis[:, None] == k) & missing & missing[:, counterpart]
        valid &= ports.directions[None, :, k] != 0
        reflection[valid] = lookup[tuple(flip)]
        mirrored |= valid
    return axis, mirrored, reflection


def build(ports, count=8):
    n = len(ports.reports)
    frames = signs(count)
    # The first copy of the input supplies exactly the real graph.
    raw = ports.targets[:n]
    missing = raw >= n
    axis, mirrored, reflection = rule(ports, missing, count)
    lookup = {tuple(f): i for i, f in enumerate(frames)}
    # Cancel at the same report. The chosen axis is unchanged on reversal.
    targets = []
    for j, frame in enumerate(frames):
        perm = direction_map(ports, frame)
        fs = np.array([lookup[tuple(f*frame)] for f in frames])
        failed = n*fs[reflection[:, perm]]+np.arange(n)[:, None]
        targets.append(np.where(missing[:, perm], failed, n*j+raw[:, perm]))
    table = np.vstack(targets)
    reverse = direction_map(ports, -np.ones(3))
    for k, back in enumerate(reverse):
        if not np.array_equal(table[table[:, k], back], np.arange(len(table))):
            raise ValueError("A transfer has no reverse")
    new = transport.Ports(ports.reports, ports.positions, ports.directions, ports.weights, table)
    return Bank(ports, frames, new, axis, mirrored)


def centred(parent):
    centre, = np.flatnonzero(parent.reports == 5854)
    return chart.restrict(parent, centre, chart.actions(parent))


def turns(bank, images):
    out = []
    for g, rotation, image in zip(chart.GROUP, chart.actions(bank.ports), images, strict=True):
        perm = bank.symmetry(g, image)
        ok = perm is not None
        if ok:
            table = bank.ports.targets
            ok = np.array_equal(perm[table], table[perm][:, rotation])
        out.append(bool(ok))
    return out
