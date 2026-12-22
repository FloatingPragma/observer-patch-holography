"""One joint sign. Contract earlier sharp effects without sampling hidden results."""

import numpy as np
from ..unison_loom import connection as field
from ..unison_spindle.law import Spindle
from ..unison_weave.law import PLUS, TEST
from ..unison import versions


class Signs:
    """Each live label is the block choice of one travelling hand.

    Local turns and transports preserve the two blocks. On each path the
    basis vectors carry their entire phases. The binary graph specifies
    exactly the remaining signs of their product amplitudes. Measured
    labels never participate again after a read and reset.
    """

    def __init__(self, n):
        self.graph = [set() for _ in range(n)]
        self.effects = {}

    def touch(self, a, b):
        if a < 0 or b < 0 or a == b or a in self.effects or b in self.effects:
            raise ValueError("invalid carrier")
        self.graph[a] ^= {b}
        self.graph[b] ^= {a}

    def component(self, a):
        seen = {a}
        todo = [a]
        while todo:
            v = todo.pop()
            for b in self.graph[v] - seen:
                seen.add(b)
                todo.append(b)
        return sorted(seen)

    def reduced(self, a):
        """Partial trace conditioned on previous effects in this component."""
        nodes = self.component(a)
        n = len(nodes)
        ket = np.ones((2,) * n, complex)
        for j, x in enumerate(nodes):
            for k, y in enumerate(nodes[:j]):
                if y in self.graph[x]:
                    address = [slice(None)] * n
                    address[j] = address[k] = 1
                    ket[tuple(address)] *= -1
        result = ket
        for j, x in enumerate(nodes):
            if x in self.effects:
                result = np.moveaxis(
                    np.tensordot(self.effects[x], result, axes=(1, j)), 0, j
                )

        def matrix(v):
            return np.moveaxis(v, nodes.index(a), 0).reshape(2, -1)

        rho = matrix(result) @ matrix(ket).conj().T
        if rho.trace().real <= 0 or not np.isfinite(rho).all():
            raise ArithmeticError("invalid conditional probability")
        return rho / rho.trace()

    def project(self, label, word, ray, u):
        if label < 0 or not self.graph[label]:
            return 1 if u < abs(np.vdot(ray, word)) ** 2 else -1
        if label in self.effects:
            raise ValueError("reused label")
        # The columns of the transported basis are sqrt(2) times the blocks.
        z = np.sqrt(2) * np.array(
            [np.vdot(ray[:3], word[:3]), np.vdot(ray[3:], word[3:])]
        )
        effect = np.outer(z.conj(), z)
        p = np.trace(self.reduced(label) @ effect)
        if not (-1e-10 <= p.real <= 1 + 1e-10 and abs(p.imag) < 1e-10):
            raise ArithmeticError("invalid projection")
        plus = u < p.real
        self.effects[label] = effect if plus else np.eye(2) - effect
        return 1 if plus else -1


def commit(journal, rays):
    journal.root = versions.hashes(journal.root, np.asarray(rays, dtype="<c16"))
    journal.snapshots[-1] = journal.root


class Knot(Spindle):
    def __init__(self, log, flag, source, instrument=None, control=False):
        super().__init__(log, flag, source)
        self.tags = np.arange(self.n)
        self.signs = Signs(self.n)
        self.instrument = instrument
        self.control = control
        self.views = []

    def sample(self, ask, rays):
        signs = np.zeros(self.n, dtype=np.int8)
        sites = np.flatnonzero(ask)
        draws = self.source.random(len(sites))
        for site, u in zip(sites, draws, strict=True):
            signs[site] = self.signs.project(
                int(self.tags[site]), self.word[site], rays[site], u
            )
        self.tags[sites] = -1
        self.word[sites] = PLUS
        return signs

    def read(self, ask):
        # Separate delivery clock and seal read, using the default analyser.
        return self.sample(ask, TEST[self.basis.astype(int)])

    def interact(self, codes, turns, links, flux):
        if self.pending is not None:
            raise ValueError("uncommitted result")
        self.tick()
        for ids, i, j, left, _ in self.layers:
            k = self.idx[ids]
            w = codes[i, left]
            if not self.control:
                for a, b in zip(
                    i[(w == 0) | (w == 80)], j[(w == 0) | (w == 80)], strict=True
                ):
                    self.signs.touch(int(self.tags[a]), int(self.tags[b]))
            a = turns[k] @ self.word[i, :, None]
            b = field.adj(turns[k]) @ self.word[j, :, None]
            changed = flux[k] != 0
            swap = changed[:, None, None]
            self.word[i] = np.where(swap, field.adj(links[k]) @ b, a)[:, :, 0]
            self.word[j] = np.where(swap, links[k] @ a, b)[:, :, 0]
            x, y = i[changed], j[changed]
            self.tags[x], self.tags[y] = self.tags[y], self.tags[x]
        ask = versions.changes(codes)
        rays = np.zeros((self.n, 5), dtype="<c16")
        for a in np.flatnonzero(ask):
            v = (
                None
                if self.instrument is None
                else self.instrument(len(self.views) + 1, int(a))
            )
            rays[a] = TEST[int(self.basis[a])] if v is None else v
            if not abs(np.vdot(rays[a], rays[a]) - 1) < 1e-11:
                raise ValueError("expected a sharp analyser")
        self.views.append(rays)
        self.pending = self.sample(ask, rays)

    def repair(self, *args):
        super().repair(*args)
        commit(self, self.views[-1])
