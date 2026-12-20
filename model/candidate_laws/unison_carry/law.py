"""A signed excess measurement on each visited link."""

import numpy as np
from ..unison_induction.law import execute
from ..unison_induction.records import verify_delivery
from ..unison_induction.slot import Induction


class Carry(Induction):
    law = "unison_carry"
    limit = 2
    carry_columns = 3

    def carry(self, peers):
        # The lower and upper excess flags are commuting local observations.
        # With one visit per edge no later gate uses that register on this report.
        groups = {}
        for (h, key), value in sorted(self.psi.items()):
            flag = tuple((k, 3 * j // 2) for k, j in key if abs(j) == 2)
            centered = tuple((k, -j // 2 if abs(j) == 2 else j) for k, j in key)
            states = groups.setdefault(flag, {})
            if (h, centered) in states:
                raise ValueError("noninjective carry")
            states[h, centered] = value
        if len(groups) > 1:
            names = sorted(groups)
            weights = [sum(abs(v) ** 2 for v in groups[x].values()) for x in names]
            index = self.index(weights)
            flag = names[index]
            self.psi = {k: v / np.sqrt(weights[index]) for k, v in groups[flag].items()}
        else:
            flag, self.psi = next(iter(groups.items()))
        change = np.zeros(len(self.edges), dtype=int)
        for k, m in flag:
            change[k] = m
        tally = dict(self.committed)
        stamps = np.zeros((len(peers), 3), dtype="<i4")
        for k, m in flag:
            tally[k] = tally.get(k, 0) + m
            a, b = self.edges[k]
            stamps[a, peers[a].index(b)] = m
            stamps[b, peers[b].index(a)] = -m
        # Accumulated only for the assertion in verify(), never used to update the hand.
        self.committed = tuple((k, v) for k, v in sorted(tally.items()) if v)
        self.verify()
        return change, stamps


def settle(level, seed, arm="minus", forward=None, fixture=None):
    return execute(Carry, level, seed, arm, forward, fixture)


def receive(sample, arm, homes=(0, 6)):
    return verify_delivery(sample, Carry.law + "_" + arm, homes, carry=True)
