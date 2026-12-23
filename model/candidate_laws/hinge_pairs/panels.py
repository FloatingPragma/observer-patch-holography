"""Spatial powers computed on external reports within eleven contacts of a home."""

import numpy as np
from ..hinge import law
from ..hinge.screen import Screen
from ..hinge_corners.kernel import contacts
from ..hinge_corners.read import decode
from .clocks import CENTRES, arrivals, opening
from .rates import split


class Panel:
    def __init__(self, s, contacts, centre):
        members = {centre}
        for radius in range(1, 11):
            members.update(s.across[list(members)].ravel())
            if radius == 4:
                self.regions = sorted(members)
        ids = self.regions + sorted(members.difference(self.regions))
        self.n = len(self.regions)
        peer, slot, back = [v[ids, :, :3] for v in contacts]
        self.own = ids
        self.returns = peer, slot, back
        index = np.zeros(s.n_homes, dtype=int)
        index[ids] = np.arange(len(ids))
        self.gather = index[peer], slot
        self.inputs = []
        self.replies = []

    def append(self, row):
        self.inputs.append(row[self.own])
        self.replies.append(row[self.returns])

    def powers(self):
        # Calibrate from differential returns inside the panel.
        inputs = np.stack(self.inputs)
        replies = np.stack(self.replies)
        aligned = np.sign(replies[0]) * replies
        dx = inputs[0] - inputs[0, :, :, :1]
        dy = aligned[1] - aligned[1, :, :, :1]
        idx = next(zip(*np.nonzero(dx)))
        gain, r = divmod(-dy[idx], dx[idx])
        if r or gain <= 0 or (dy + gain * dx).any():
            raise ValueError("Gain not identified")
        # Each first reply has the corner count as magnitude after division.
        launch = decode(2 * aligned[:1], 2 * gain)
        data = decode(aligned[2::2] + gain * inputs[1::2], 2 * gain)
        z = np.concatenate((launch, data))
        peer, slot = self.gather

        def step(v):
            # A length-six walk from any retained home never exits the panel.
            return (v[:, peer, slot] * np.sign(inputs[0])).sum(axis=-1)

        out = []
        for i in range(4):
            out.append(z[:, : self.n, :])
            if i < 3:
                z = -step(step(z))
        return int(gain), split(np.stack(out))


def collect(seed, control):
    s = Screen(5)
    digest = []
    (first,) = arrivals(s, law.opening(s, seed), 1, control, digest)
    second = int(seed == 14130255)
    op, visited, marked = opening(s, first, second, second)
    links = contacts(s, False)
    panels = [Panel(s, links, c) for c in CENTRES]
    for t, b in enumerate(arrivals(s, op, 21, control, digest)):
        if t == 0:
            h, i, k = [v[visited, :, 0] for v in links]
            total = abs(b[h, i, k]).sum(axis=1)
            if np.any(total != (5 if control else 315) * (6 + 2 * marked[visited])):
                raise ValueError("Nonuniform count")
        for panel in panels:
            panel.append(b)
    return digest, [panel.powers() for panel in panels]
