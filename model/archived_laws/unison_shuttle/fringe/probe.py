"""Additional independent instruments on the two sides of a real Shuttle update."""

import numpy as np
from ...chime import memory
from ...unison.versions import hashes

N = 4096
KEY = 31871
PROTOCOL = b"shuttle-fringe-v1:4096:3,2:5"


def opening(native):
    tag = np.broadcast_to(np.frombuffer(PROTOCOL, "u1"), (len(native), len(PROTOCOL)))
    return hashes(native, tag)


def commit(previous, links, native, edge, corner):
    return hashes(previous, previous[links], native, edge, corner)


def probabilities(bounced, circuits):
    """Project each returned pair onto its preparation, and read the dark path."""
    miss = []
    for d, j in ((3, slice(0, 3)), (2, slice(3, 5))):
        psi = bounced[:, j, j] / np.sqrt(d)
        identity = np.eye(d) / np.sqrt(d)
        amplitude = np.trace(psi, axis1=-1, axis2=-2) / np.sqrt(d)
        orthogonal = psi - amplitude[:, None, None] * identity
        miss.append(np.sum(abs(orthogonal) ** 2, axis=(1, 2)))
    dark = np.sum(abs((circuits - np.eye(5)) / (2 * np.sqrt(5))) ** 2, axis=(1, 2))
    return np.stack(miss, axis=1), dark


class Instrument:
    def __init__(self, seed, arm):
        self.rng = np.random.default_rng([seed, KEY, {"a": 0, "b": 1}[arm]])
        self.rows = []

    def open(self, log, native, edges, rings):
        self.links = np.array(log["neighbors"])
        self.faces = np.array(log["faces"])
        self.slot = memory.chart(log)[2]
        self.m = len(edges)
        self.corners = self.faces.max() + 1
        self.rings = rings
        self.previous = opening(native)

    def depart(self, forward):
        # Columns label the retained half of each maximally entangled pair.
        # Move both block preparations as one batch. Normalize at projection.
        self.sent = forward(np.eye(5, dtype=complex))

    def count(self, p):
        if not np.isfinite(p).all() or p.min() < -1e-10 or p.max() > 1 + 1e-10:
            raise ArithmeticError("invalid detector probability")
        # Every trial gets its own uniform variate. Keep only local totals.
        shots = self.rng.random((*p.shape, N))
        return np.sum(shots < p[..., None], axis=-1, dtype="<u2")

    def arrive(self, inverse, trip):
        back = inverse(self.sent)
        self.sent = None
        circuits = np.empty((self.corners, 5, 5), complex)
        for corners, edges, rev in self.rings:
            flying = np.broadcast_to(np.eye(5), (len(corners), 5, 5))
            for side, flip in zip(edges.T, rev.T, strict=True):
                flying = trip(side, flip, flying)
            circuits[corners] = flying
        misses, dark = probabilities(back, circuits)
        self.counts = self.count(misses), self.count(dark)

    def write(self, native):
        m, d = self.counts
        self.previous = commit(
            self.previous, self.links, native, m[self.slot], d[self.faces]
        )
        self.rows.append((m, d, self.previous))

    def reports(self):
        return {
            k: np.stack(v)
            for k, v in zip(("misses", "dark", "roots"), zip(*self.rows), strict=True)
        }
