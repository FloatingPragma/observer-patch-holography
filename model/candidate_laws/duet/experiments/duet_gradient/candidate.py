"""One additional integer at a contact, separate from its signed electric record."""

import numpy as np

from ... import candidate as duet


class Gradient(duet.ExponentialRepair):
    parts = 25

    def __init__(self, loads, *graph):
        super().__init__(loads, *graph)
        self.work = np.zeros(len(self.mesh.pair), dtype=np.int64)
        self._edge = None

    def compare(self, event, rng=None, recorded_choices=None, analyser_override=None):
        self._edge = None if event.kind == "face" else event.index
        try:
            return super().compare(event, rng, recorded_choices, analyser_override)
        finally:
            self._edge = None

    def readiness_prices(self, home, store_levels):
        if self._edge is None:
            return store_levels, {}
        f = int(self.divergence[home, self._edge] * self.work[self._edge])
        return [(n + max(f, 0) / self.parts, m) for n, m in store_levels], dict(
            incoming=f
        )

    def apply(self, opportunity):
        record = super().apply(opportunity)
        before, after = record["before"], record["after"]
        i = opportunity.index
        if opportunity.kind != "face":
            if before != after:
                # The amount into the first endpoint includes half the writing cost.
                def amount(b):
                    return (
                        b["reserve2"][0]
                        + 2 * (b["load"][0] - 1) ** 2
                        + b["electric"][0] ** 2
                    )

                self.work[i] += self.parts * (amount(after) - amount(before))
            return record

        edges = self.face_edges[i]
        cycle = self.cycles[edges, i]
        if record["outcome"] == "released":
            # Use just the change of inventory on this pentagon. On zero-sum
            # inputs the cycle Laplacian has inverse (5 I - L)/5.
            homes = list(self.face_homes[i])
            d = self.divergence[np.ix_(homes, edges)]
            gain = np.subtract(after["reserve2"], before["reserve2"])
            gain += abs(d) @ (
                np.square(after["electric"]) - np.square(before["electric"])
            )
            assert gain.sum() == 0
            flow = (self.parts // 5) * d.T @ (5 * gain - d @ (d.T @ gain))
            assert np.array_equal(d @ flow, self.parts * gain)
            self.work[edges] += flow
        self.work[edges] -= ((int(cycle @ self.work[edges]) + 2) // 5) * cycle
        return record
