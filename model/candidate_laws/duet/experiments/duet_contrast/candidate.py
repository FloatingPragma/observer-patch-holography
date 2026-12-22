"""A local variant of Duet for settled work. Ordinary load and face operations."""

import numpy as np

from model.candidate_laws.duet import candidate as duet


class Contrast(duet.ExponentialRepair):
    """Use one posted memory per home until the next publication.

    A ready donor can pay a recipient who is waiting. The comparison
    gate on load and face events, including the strict, is unchanged.
    """

    def __init__(self, loads, graph, *, pay_waiting=True, memory=True):
        super().__init__(loads, *graph)
        self.pay_waiting = pay_waiting
        self.memory = memory
        self.quote = [0.0] * self.mesh.n
        self.neighbours = [[] for _ in self.quote]
        for x, y in self.mesh.pair:
            self.neighbours[x].append(int(y))
            self.neighbours[y].append(int(x))
        self.rounds = int(duet.sphere._flood(self.neighbours)["latest_seal_version"])

    def publish(self, posted):
        """Post the two parties' last shared signed readings in native pair order."""
        if len(posted) != len(self.mesh.pair):
            raise ValueError("Missing contact")
        bills = [0] * self.mesh.n
        for (x, y), e in zip(self.mesh.pair, posted, strict=True):
            bills[x] += e**2
            bills[y] += e**2
        banks = [{h} for h in range(self.mesh.n)]
        values = [0.0] * self.mesh.n
        for _ in range(self.rounds):
            banks = [
                banks[h].union(*(banks[j] for j in row)) for h, row in enumerate(self.neighbours)
            ]
            values = [
                (bills[h] + sum(values[j] for j in row)) / (len(row) + 1)
                for h, row in enumerate(self.neighbours)
            ]
        assert all(len(b) == self.mesh.n for b in banks)
        self.quote = values if self.memory else [0.0] * self.mesh.n
        return bills

    def readiness_prices(self, home, store_levels):
        extra = self.quote[home]
        return [(n + extra, g) for n, g in store_levels], dict(posted=extra)

    def apply(self, opportunity):
        if opportunity.kind == "reserve" and self.pay_waiting:
            # Duet calls apply on unanimous readiness. This gate needs disagreement.
            before = self.snapshot(opportunity)
            return dict(
                kind="reserve",
                index=opportunity.index,
                choice=opportunity.choice,
                before=before,
                after=before,
                outcome="both_ready",
            )
        return super().apply(opportunity)

    def compare(self, event, rng=None, recorded_choices=None, analyser_override=None):
        record, replies = super().compare(event, rng, recorded_choices, analyser_override)
        if self.pay_waiting and event.kind == "reserve":
            donor = event.choice
            if replies[donor]["answer"] == "ready" and replies[1 - donor]["answer"] == "wait":
                # Both local measurements already ran, including the waiting filter.
                record = super().apply(event)
                self.budget_check()
        return record, replies
