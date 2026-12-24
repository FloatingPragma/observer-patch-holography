"""Compare reports out to eleven contacts. Only the launch needs twenty-five."""

import numpy as np
from ..hinge import law
from ..hinge.screen import Screen
from ..hinge_corners.kernel import contacts
from ..hinge_corners.read import decode
from .clocks import CENTRES, arrivals, opening
from .rates import split


class Panel:
    def __init__(self, s, contacts, centre):
        self.size = s.n_homes
        members = {centre}
        for radius in range(1, 11):
            new = set(s.across[list(members)].ravel()).difference(members)
            if radius == 1:
                odd = set(new)
            elif radius == 3:
                odd.update(new)
            members.update(new)
            if radius == 4:
                self.regions = sorted(members)
        ids = self.regions + sorted(members.difference(self.regions))
        self.n = len(self.regions)
        peer, slot, back = [v[ids, :, :3] for v in contacts]
        self.odd = np.array([v in odd for v in self.regions])
        self.own = ids
        for _ in range(14):
            members.update(s.across[list(members)].ravel())
        self.first_ids = ids + sorted(members.difference(ids))
        self.wide = [v[self.first_ids, :, :3] for v in contacts]
        self.returns = peer, slot, back
        index = np.full(s.n_homes, -1, dtype=int)
        index[ids] = np.arange(len(ids))
        self.gather = index[peer], slot
        self.inputs = []
        self.replies = []

    def append(self, row):
        if not self.inputs:
            self.initial = row[self.first_ids]
            self.launch = abs(row[tuple(self.wide)])
        self.inputs.append(row[self.own])
        self.replies.append(row[self.returns])

    def powers(self, gain=None):
        # Calibrate from differential returns inside the panel.
        inputs = np.stack(self.inputs)
        replies = np.stack(self.replies)
        aligned = np.sign(replies[0]) * replies
        dx = inputs[0] - inputs[0, :, :, :1]
        dy = aligned[1] - aligned[1, :, :, :1]
        idx = next(zip(*np.nonzero(dx)))
        if gain is None:
            gain = int(-dy[idx] // dx[idx])
        if gain <= 0 or (dy + gain * dx).any():
            raise ValueError("Gain not identified")
        # Each first reply has the corner count as magnitude after division.
        launch = decode(2 * aligned[:1], 2 * gain)
        data = decode(aligned[2::2] + gain * inputs[1::2], 2 * gain)
        z = np.concatenate((launch, data))
        peer, slot = self.gather

        def step(v):
            # A length-six walk from any retained home never exits the panel.
            return (v[:, peer, slot] * np.sign(inputs[0]) * (peer >= 0)).sum(axis=-1)

        out = []
        for i in range(4):
            out.append(z[:, : self.n, :])
            if i < 3:
                z = -step(step(z))
        # Only the initial reports need a radius of 25. For the other
        # readings a radius of eleven suffices. Paths to the inner
        # four-contact panel have at most twenty edges from launch.
        index = np.full(self.size, -1, dtype=int)
        index[self.first_ids] = np.arange(len(self.first_ids))
        src, col = index[self.wide[0]], self.wide[1]
        first = decode(2 * self.launch[None], 2 * gain)[0]

        def extend(v):
            return (v[src, col] * np.sign(self.initial) * (src >= 0)).sum(axis=-1)

        initial = [first[: self.n]]
        for _ in range(10):
            first = -extend(extend(first))
            initial.append(first[: self.n])
        return int(gain), self.odd, split(np.stack(out)), split(np.stack(initial))


def collect(seed, control):
    s = Screen(5)
    digest = []
    (first,) = arrivals(s, law.opening(s, seed), 1, control, digest)
    second = int(seed == 14130255)
    op, visited, marked = opening(s, first, second, seed - 14130254)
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
    readings = []
    for i, panel in enumerate(panels):
        # Learn the gain only on the training disk. Verify it independently elsewhere.
        gain = None if i % 3 == 0 else readings[-1][0]
        readings.append(panel.powers(gain))
    return digest, readings
