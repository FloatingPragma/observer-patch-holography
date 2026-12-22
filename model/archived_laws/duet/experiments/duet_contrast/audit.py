"""Reconstruct local books, and test the release kernel against the native operations."""

from copy import deepcopy
from itertools import product
from math import prod

import numpy as np

from model.candidate_laws.duet.quantum.instrument import Branch
from . import weigh
from .candidate import Contrast, duet


def verify_records():
    contacts = weigh.layout()[0]
    digest, runs = weigh.trials()
    assert digest == "4c1e03517ab1142b8000ba44955460ab0a6289c2b28eab457eda6013cecc8d35"
    for (gate, arm, h), (cut, rows) in runs:
        signs = [0] * 30
        charges = [6] * 20
        if arm == 2:
            charges[:2] = [7, 7]
        single = arm == 2
        for t, (k, i, j, mask, out, q, q2, *readings) in enumerate(rows):
            homes = contacts[k, i, j]
            assert q == [charges[a] for a in homes]
            if t == cut:
                assert single and charges[h] == 8 and sum(charges) == 122
            if k == 2:
                payer, recipient = homes[j], homes[1 - j]
                if mask == ((1 << j) if gate else 3):
                    if charges[payer] > 6:
                        expected = 4
                        charges[payer] -= 1
                        charges[recipient] += 1
                        if t >= cut:
                            assert t == len(rows) - 1 and payer == h
                    else:
                        expected = 6
                else:
                    expected = 5 if mask == 3 else 0
            elif k == 1:
                assert single and t >= cut
                expected = 3 if mask == 31 else 0  # Stable on a unanimous face.
            else:
                expected = 0
                if mask == 3:
                    if single:
                        expected = 1
                    else:
                        assert homes == [0, 1] and t < cut and len(readings) == 5
                        assert set(readings[-2:]) <= {3, 4}
                        expected = 2
                        charges[:2] = [7, 7]
                        signs[i] = 1 if arm == 1 else -1
                        single = True
                assert readings[0] == signs[i]
            assert expected == out and q2 == [charges[a] for a in homes]
        assert rows[-1][4] == 4
        assert sum(charges) + 2 * sum(x * x for x in signs) == (122 if arm == 2 else 124)


def verify_branches():
    graph = duet.graph()
    contacts = weigh.layout()[0]
    for gate, h in product(range(2), range(20)):
        sim = Contrast([2, 0] + [1] * 18, graph, pay_waiting=bool(gate))
        sim.hands[:] = np.eye(5)[4]
        sim.reserve2[:] = 6
        sim.energy2 = sim.total()
        row, _ = sim.compare(
            duet.Opportunity("load", sim.mesh.pair.tolist().index([0, 1]), 0),
            Branch([0, 0]),
            analyser_override={0: np.eye(5), 1: np.eye(5)},
        )
        assert row["outcome"] == "strict"
        # This is a calculation at each admissible price placement.
        # The separate release archives reach the placements by payments.
        sim.reserve2[:] = 6
        sim.reserve2[h] = 8
        sim.check()
        sim.publish(sim.electric.tolist())
        np.testing.assert_array_equal(sim.quote, weigh.layout()[2])
        for index in range(30):
            pair = contacts[0, index, 0]
            assert sim.mesh.pair[index].tolist() == pair
            if h not in pair:
                continue
            pos = pair.index(h)
            op = duet.Opportunity("reserve", index, pos)
            other = pair[1 - pos]
            move = 0.0
            for bits in product(range(2), repeat=2):
                run = deepcopy(sim)
                record, replies = run.compare(op, Branch(bits))
                chance = prod(r["probabilities"][b] for b, r in zip(bits, replies, strict=True))
                if record["outcome"] == "transferred":
                    move += chance
                    assert run.reserve2[other] == run.reserve2[h] == 7
            r = weigh.rate(other, 6, 1.0)
            expected = weigh.rate(h, 8, 1.0) * ((1 - r) if gate else r)
            assert abs(move - expected) < 1e-12
    return True


if __name__ == "__main__":
    verify_records()
    verify_branches()
