"""A signed port reading allocates the work of an odd Duet move."""

from functools import cache

import numpy as np

from model.candidate_laws.duet import candidate as duet

NAME = "duet_split"


@cache
def projectors(port):
    """Spectral projections for the outward difference H_p - H_opposite."""
    ports = duet.ports
    delta = ports.H[port] - ports.H[ports.OPPOSITE[port]]
    j = duet.FRAME.conj().T @ delta @ duet.FRAME
    square = j @ j
    result = np.stack(((square - j) / 2, np.eye(5) - square, (square + j) / 2))
    result.setflags(write=False)
    return result


class Split(duet.ExponentialRepair):
    """Use Duet's comparison with one extra meter after both approvals.

    With pay=False the same measurement is made but transfers no work.
    This control retains the back action on the hand.
    """

    def __init__(self, loads, mesh, divergence, cycles, *, pay=True):
        super().__init__(loads, mesh, divergence, cycles)
        self.pay = pay
        self._meter = None
        self._payment = 0

    def compare(self, event, rng=None, recorded_choices=None, analyser_override=None):
        # The parent validates its own detector list. The extra answer is
        # kept last in the packet, though taken before the turn.
        saved = None
        if recorded_choices and recorded_choices[-1].get("kind") == "split":
            saved = recorded_choices[-1:]
            recorded_choices = recorded_choices[:-1]
        answer = []
        self._meter = answer, rng, saved, recorded_choices is not None
        try:
            record, readings = super().compare(event, rng, recorded_choices, analyser_override)
        finally:
            self._meter = None
            self._payment = 0
        if saved and (not answer or saved[0]["home"] != answer[0]["home"]):
            raise ValueError("unexpected split answer")
        return record, readings + answer

    def apply(self, opportunity):
        if opportunity.kind == "load":
            a, b = self.actors(opportunity)
            if abs(self.load[a] - self.load[b]) == 1:
                if self._meter is None:
                    raise ValueError("an odd comparison requires a meter")
                answer, rng, saved, replay = self._meter
                if replay and not saved:
                    raise ValueError("missing split answer")
                holder = a if self.load[a] != 1 else b
                port = int(self.mesh.port[opportunity.index])
                if holder == b:
                    port = int(duet.ports.OPPOSITE[port])
                rays = projectors(port) @ self.hands[holder]
                weights = np.sum(abs(rays) ** 2, axis=1)
                i, probability = self.measure(answer, weights, [-1, 0, 1], rng, saved)
                if probability <= 0:
                    raise ValueError("impossible split answer")
                answer[0].update(kind="split", home=holder)
                self.hands[holder] = rays[i] / np.linalg.norm(rays[i])
                if self.pay:
                    self._payment = (i - 1) * (1 if holder == a else -1)
        return super().apply(opportunity)

    def load_branch(self, index, winner):
        x, y, e, qa, qb = super().load_branch(index, winner)
        if x != self.load[self.mesh.pair[index, 0]]:
            qa += self._payment
            qb -= self._payment
        return x, y, e, qa, qb
