"""Reconstruct the full quantum load instrument from the two endpoints' bills."""

from collections import defaultdict
from copy import deepcopy
from itertools import product
import json
from math import pi, prod
from pathlib import Path
import sys

import numpy as np

from ... import candidate as law
from ...quantum import instrument as lab
from ...receipts import same

OUT = Path(__file__).with_suffix(".json")
ENDS = (1, 2)


def from_bills(op, port, outcome, loads, prices, changed=False):
    """No edge value enters. The classical comparison has already been made."""
    n, m = loads
    r, s = prices
    gain = m[0] - n[0]
    readers = [i for i in range(2) if n[i] != 1 and m[i] == 1]
    turn = law.pulse(port, (2 * op.choice - 1) * pi / 6)
    action = np.kron(turn, turn.conj().T)
    recovered = None
    if outcome == "insufficient_reserve":
        action = lab.I2
    elif gain:
        assert abs(gain) == 1 and m[1] - n[1] == -gain
        strict = outcome == "strict"
        delta = s[1] - r[0]
        assert delta == s[0] - r[1] and delta % 2
        recovered = gain * ((1 if strict else -1) - delta) // 2
        # Test the alternative that drops this phase while retaining the bills.
        phase = 0 if changed else recovered
        u = np.diag(np.exp(1j * phase * np.array([1 / 9] * 3 + [-1 / 6] * 2)))
        if strict:
            action = action @ law.STRICT_SIGN
        action = lab.SWAP @ np.kron(u, u.conj().T) @ action
    gate = {}
    energy = np.array([0, 1, 1, law.GAMMA, law.GAMMA])
    stores = np.asarray(r)[:, None] / 2 - energy
    ready = np.exp((-0.5 + 1j) * law.BETA * stores)
    wait = np.sqrt(1 - np.abs(ready) ** 2)
    for i, j in product(range(2), repeat=2):
        a, b = (ready, wait)[i][0], (ready, wait)[j][1]
        filters = np.diag(np.kron(a, b))
        if i or j:
            gate[i, j] = filters
            continue
        for work in product(range(3), repeat=len(readers)):
            for tags in product(range(5), repeat=len(readers)):
                local = [lab.IDENTITY, lab.IDENTITY]
                for axis, k, t in zip(readers, work, tags, strict=True):
                    v = law.basis(ENDS[axis])[:, t]
                    local[axis] = np.outer(v, v.conj()) @ lab.WORK[k]
                gate[0, 0, *work, *tags] = np.kron(*local) @ action @ filters
    return recovered, gate


def prepare(graph, e, incoming):
    """Write on 1–2 and move zero, one or two probes onto its ends."""
    loads = np.ones(20, int)
    loads[1:3] = [1 - e, 1 + e]
    loads[0], loads[3] = incoming
    sim = law.ExponentialRepair(loads, *graph)
    sim.reserve2[:4] = [16, 18, 20, 24]
    sim.energy2 = sim.total()
    sim.hands[:] = np.eye(5)[4]
    for i, x in [(0, [1, 2j, -1, 0.7j, 2]), (3, [1j, -0.7, 2j, 1, -2])]:
        sim.hands[i] = np.asarray(x) / np.linalg.norm(x)
    if e:
        row, _ = sim.compare(lab.event(sim, ENDS, 0), lab.Branch((0, 0, 2, 2, 0, 0)))
        assert row["outcome"] == "strict"
    for a, b in ((0, 1), (3, 2)):
        if sim.load[a] == 1:
            continue
        bit = int((a < b) == (sim.load[a] == 0))
        op = lab.event(sim, sorted((a, b)), bit)
        row, _ = sim.compare(op, lab.Branch((0, 0, 2, 0)))
        assert row["outcome"] == "odd" and sim.load[a] == 1
    sim.check()
    return sim


def check(sim, choice):
    op = lab.event(sim, ENDS, choice)
    ref, bill = lab.pair_branches(sim, op)
    args = (
        op,
        int(sim.mesh.port[op.index]),
        bill["outcome"],
        [bill[k]["load"] for k in ("before", "after")],
        [bill[k]["reserve2"] for k in ("before", "after")],
    )
    e, candidate = from_bills(*args)
    if e is not None:
        assert e == bill["before"]["electric"][0]
    _, erased = from_bills(*args, changed=True)
    assert candidate.keys() == ref.keys() == erased.keys()
    state = np.kron(*sim.hands[list(ENDS)])
    mass = defaultdict(float)
    difference = 0.0
    for key, matrix in candidate.items():
        assert np.max(abs(matrix - ref[key])) < 1e-12
        p = float(np.linalg.norm(matrix @ state) ** 2)
        difference += abs(p - np.linalg.norm(erased[key] @ state) ** 2)
        for n in range(len(key) + 1):
            mass[key[:n]] += p
    assert abs(mass[()] - 1) < 1e-12
    # Direct execution checks outcome indices, each conditional probability
    # vector and the outgoing pair up to the arbitrary overall phase.
    for key, matrix in candidate.items():
        assert mass[key] > 1e-14
        trial = deepcopy(sim)
        draw = lab.Branch(key)
        _, replies = trial.compare(op, draw)
        assert tuple(draw.indices) == key
        for n, reply in enumerate(replies):
            prefix = key[:n]
            for k, p in enumerate(reply["probabilities"]):
                assert abs(p - mass[prefix + (k,)] / mass[prefix]) < 1e-11
        p = prod(x["probabilities"][i] for x, i in zip(replies, key, strict=True))
        assert abs(p - mass[key]) < 1e-12
        post = np.kron(*trial.hands[list(ENDS)])
        expected = matrix @ state / np.sqrt(mass[key])
        assert abs(abs(np.vdot(post, expected)) - 1) < 1e-12
    return dict(
        choice=choice,
        outcome=bill["outcome"],
        loads=args[3],
        half_units=args[4],
        inferred=e,
        indices=len(ref),
        erased_total_variation=float(difference / 2),
    )


def collect():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    graph = law.graph()
    cases = {}
    for e in (-1, 1):
        for incoming, setting in (((2, 1), 0), ((1, 2), 1), ((2, 0), 0), ((0, 2), 1)):
            sim = prepare(graph, e, incoming)
            row = check(sim, setting)
            assert row["inferred"] == e and row["erased_total_variation"] > 1e-5
            cases[f"{e}_{incoming[0]}{incoming[1]}"] = row
        cases[f"hold_{e}"] = check(prepare(graph, e, (2, 1)), 1)
    cases["quiet"] = check(prepare(graph, 1, (1, 1)), 0)
    for setting in (0, 1):
        floor = lab.opening(graph, ENDS, (2, 1), (6, 6))
        cases[f"refuse_{setting}"] = check(floor, setting)
    for row in cases.values():
        if row["inferred"] is None:
            assert row["erased_total_variation"] == 0
    return dict(indices=sum(r["indices"] for r in cases.values()), cases=cases)


def verify():
    actual = collect()
    if not same(actual, json.loads(OUT.read_text())):
        raise ValueError("Bill reconstruction changed")
    return actual


if __name__ == "__main__":
    if sys.argv[1:] == ["--write"]:
        OUT.write_text(json.dumps(collect(), indent=2) + "\n")
    else:
        print(json.dumps(verify(), indent=2))
