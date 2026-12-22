"""A bounded response to two reports of the same closing impulse."""

import numpy as np

from ...unison_loom.connection import H, Mesh, S


class Pair:
    """One instance per settlement. No access to the field or the random source."""

    def bind(self, info):
        mesh = Mesh(info)
        self.lower = mesh.ends[:, 0]
        peers = info["partners"]
        self.slot = [peers[i].index(j) for i, j in mesh.ends]
        corners = [[] for _ in mesh.ends]
        for indices, paths, backwards in mesh.rings:
            for vertex, path, reverse in zip(indices, paths, backwards, strict=True):
                for edge, flip in zip(path, reverse, strict=True):
                    corners[edge].append(
                        (vertex, (-1 if flip else 1) * 6 * H / len(path))
                    )
        if any(len(pair) != 2 for pair in corners):
            raise ValueError("Expected two incident corner reports")
        self.site = np.array([[i for i, _ in pair] for pair in corners])
        self.weight = np.array([[w for _, w in pair] for pair in corners])
        self.variance = (1 + (13 / 25) * (self.weight**2).sum(axis=1)) / S
        self.last = None

    def remember(self, codes, lo, hi, rate):
        own = codes[self.lower, self.slot].astype(int)
        flow = own // 3 % 3 - own // 27
        # Both endpoints have these reports. Nothing from the next visit.
        loops = (2 * rate[:, 1] - 3 * rate[:, 3]) / 5
        impulse = (self.weight * loops[self.site]).sum(axis=1)
        self.last = ((lo + hi) / 2 + flow - impulse) / self.variance

    def bias(self, previous):
        if self.last is None:
            raise ValueError("No previous comparison")
        return np.tanh(S * previous + self.last)

    def pulse(self, mesh):
        # The existing experiment interface calls this once. No external kick.
        return 0.0

    def offset(self, close):
        """Ordinary closing meter."""

    def exchange(self, base):
        instrument = self

        class Receiver(base):
            def __init__(self, info, flag, source):
                super().__init__(info, flag, source)
                instrument.bind(info)

            def repair(self, codes, lo, hi, rate, close, flag, lab=None):
                instrument.offset(close)
                super().repair(codes, lo, hi, rate, close, flag, lab)
                instrument.remember(codes, lo, hi, rate)

        return Receiver


class Challenge(Pair):
    """Same first reading from either a field impulse or a meter offset."""

    def __init__(self, field, polarity):
        self.field = field
        self.polarity = polarity
        self.pending = None

    def pulse(self, mesh):
        from ..electric_response.apparatus import Experiment
        from ...unison_loom.connection import central

        impulse = Experiment(False, self.polarity).pulse(mesh)
        if self.field:
            return impulse
        self.pending = central(impulse)
        return 0.0

    def offset(self, close):
        # The generator passes a fresh meter sample before either endpoint
        # commits it. The offset is part of the specified first detector.
        if self.pending is not None:
            close += self.pending
            self.pending = None
