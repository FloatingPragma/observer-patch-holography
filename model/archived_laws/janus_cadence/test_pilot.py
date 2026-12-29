"""Check blind prefixes and later replies with free opening products."""

import json
from itertools import product

from . import pilot, trial


def test_receipts():
    result = pilot.collect()
    assert result == json.loads(pilot.RECORD.read_text(encoding="utf-8"))
    times = result["release"]["scores"]
    assert times["identified"] + times["ambiguous"] == 32
    assert times["first_alone_ties"] > times["ambiguous"] > 0
    assert times["local_lag_1"] + times["local_lag_0"] == 32


def test_local_decoder():
    # Build inputs from the two-register contact itself. Use all triples
    # of contact types and every first combination of incoming bits.
    for mark, first in product(range(8), repeat=2):
        own, heard = [first & 1], []
        slots = [(False, False) if mark >> k & 1 else None for k in range(3)]
        for t in range(10):
            heard.append(tuple((t + first) >> k & 1 for k in range(3)))
            value = own[max(t - 1, 0)]
            for k, other in enumerate(heard[-1]):
                action, slots[k] = trial.law.contact(slots[k], own[t] ^ other)
                value ^= action
            candidates = pilot.actions(own, heard)
            assert value == pilot.next_bit(own, candidates, mark)
            own.append(value)
        assert mark in pilot.calibrate(own[:7], heard[:6])
