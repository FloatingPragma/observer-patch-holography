"""Record-aware recovery on a mobile hand. No hidden hand amplitudes as inputs."""

import gzip
from hashlib import sha256
import json
import sys
from itertools import combinations
from math import ceil, log, pi

import numpy as np

from ... import candidate as law
from .. import triplet_memory
from ..row_04 import mobile

PIN = "b89d25b04b099ca2d73c9f49f7ac8c7be696e582f51973947265503b6bf3f119"


def archive():
    raw = gzip.decompress(mobile.ARCHIVE.read_bytes())
    if sha256(raw).hexdigest() != PIN:
        raise ValueError("Wrong mobile hand release")
    return json.loads(raw)


def hand(rows, upper):
    """Fixed-path Kraus product up to a scalar within the chosen sector.

    Rebuild the public ledger from the booked opening and local operations.
    On a move, the two extra detector readings act on the displaced single.
    The link phase on the transported sign is scalar in either block.
    """
    sim = mobile.opening(law.graph(), "D" if upper else "T")
    holder = 0
    use = slice(3, 5) if upper else slice(0, 3)
    product = np.eye(2 if upper else 3, dtype=complex)
    turns = moves = ticks = questions = 0
    for kind, idx, choice, mask, *tags in rows:
        event = law.Opportunity(mobile.KINDS[kind], idx, choice)
        actors = sim.actors(event)
        if holder in actors:
            questions += 1
            assert sim.load[holder] == 2
            incoming = sim.store_levels(holder)
            _, (yes, no) = sim.readiness_amplitudes(incoming)
            approved = (mask >> actors.index(holder)) & 1
            ticks += approved
            product = (yes if approved else no)[use, None] * product
            product /= np.linalg.norm(product)
        if mask != (1 << len(actors)) - 1:
            assert not tags
            continue
        row = sim.apply(event)
        if (
            holder not in actors
            or kind != 0
            or row["outcome"] == "insufficient_reserve"
        ):
            assert not tags
            continue
        assert row["outcome"] == "odd"
        port = int(sim.mesh.port[idx])
        sense = (1 - 2 * actors.index(holder)) * (2 * choice - 1)
        product = law.pulse(port, sense * pi / 6)[use, use] @ product
        turns += int(port != 1)
        if sim.load[holder] == 1:
            holder = actors[1 - actors.index(holder)]
            moves += 1
            assert len(tags) == 2 and sim.load[holder] == 2
        else:
            assert not tags
    return product, dict(
        questions=questions, ticks=ticks, turns=turns, moves=moves, end=holder
    )


def optimum(k):
    """Conditional Bell fidelity and exact reversal chance on a maximally mixed code."""
    if k.ndim != 2 or k.shape[1] != 2 or k.shape[0] < 2 or not np.linalg.norm(k):
        raise ValueError("A nonzero two-column code map is required")
    a, b = np.linalg.svd(k, compute_uv=False)
    return 0.5 + a * b / (a * a + b * b), 2 * b * b / (a * a + b * b)


def turns_for(homes, error):
    """Sufficient turns at every lower home for the uniform channel estimate."""
    if not 1 <= homes <= 20 or not 0 < error < 1:
        raise ValueError("Check number of hands or error tolerance")
    return ceil(log(3 * homes / error**2) / triplet_memory.LOSS)


def replay(rows, upper):
    """Check independent superpositions via the full comparison and its sharp tags."""
    block = slice(3, 5) if upper else slice(0, 3)
    probes = (
        np.array([[1, 0], [1, 1j]]) if upper else np.array([[1, 0, 0], [1, 1j, -1]])
    )
    k, counts = hand(rows, upper)
    values = []
    for u in probes:
        sim = mobile.opening(law.graph(), "D" if upper else "T")
        u = u / np.linalg.norm(u)
        sim.hands[0, block] = u
        total = 0.0
        for kind, index, setting, mask, *tags in rows:
            op = law.Opportunity(mobile.KINDS[kind], index, setting)
            actors = sim.actors(op)
            choices = [
                dict(answer="ready" if mask & (1 << i) else "wait")
                for i in range(len(actors))
            ]
            choices.extend(dict(answer=t) for t in tags)
            before, answers = sim.compare(op, recorded_choices=choices)
            if 2 in before["before"]["load"]:
                i = before["before"]["load"].index(2)
                total += log(answers[i]["probabilities"][1 - ((mask >> i) & 1)])
        held = sim.hands[counts["end"], block]
        predicted = k @ u
        overlap = abs(np.vdot(held, predicted)) / np.linalg.norm(predicted)
        np.testing.assert_allclose(overlap, 1, rtol=0, atol=2e-12)
        values.append(total - 2 * log(np.linalg.norm(predicted)))
    np.testing.assert_allclose(values[0], values[1], rtol=0, atol=2e-9)


def audit():
    rows = archive()
    report = {}
    for code in ("D", "T"):
        k, counts = hand(rows[code], code == "D")
        report[code] = dict(
            counts=counts,
            codes={
                f"{i}{j}": optimum(k[:, [i, j]])
                for i, j in combinations(range(k.shape[1]), 2)
            },
        )
    return report


if __name__ == "__main__":
    if "--replay" in sys.argv:
        for label, records in archive().items():
            if label in ("T", "D"):
                replay(records, label == "D")
                print(label, "matched the native comparison", flush=True)
    print(json.dumps(audit(), indent=2))
    print("Turns for 20 homes, 1 percent", turns_for(20, 0.01))
