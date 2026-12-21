"""Three successive face records test a local Maxwell update on two cell choices."""

from copy import deepcopy
from fractions import Fraction as F
import json
from math import exp
from pathlib import Path

import numpy as np

from .. import candidate as law
from ..quantum.instrument import event
from ..receipts import same
from . import split_release as sr
from .release import touch

RECEIPT = Path(__file__).with_suffix(".json")
RING = (0, 1, 2, 3, 4, 0)
# Directed half payments before each vacancy crossing in walk order.
FUND = {
    1: [[(0, 1)], [], [], [(3, 4)], [(1, 0), (2, 3), (3, 4)]],
    -1: [[], [(3, 2)], [(4, 0), (0, 1)], [], [(1, 0), (0, 4)]],
}


def edge(sim, a, b):
    return event(sim, sorted((a, b)), int(a < b))


def plateau(sim):
    sites = set(RING)
    assert sim.face_homes[0] == RING[:-1] and touch(sim, sites) == F(3, 8)
    assert sum(sim.reserve2[:5]) == 32 and np.all(sim.reserve2[5:] == 6)
    assert sim.load[10] == 2 and sum(sim.load[5:] != 1) == 1
    # Check every disjoint ready offer. Wait branches cannot change these lists.
    for kind, count in (("face", 12), ("load", 30), ("reserve", 30)):
        for k in range(count):
            homes = sim.actors(law.Opportunity(kind, k, 0))
            if sites.isdisjoint(homes):
                for choice in range(len(homes)):
                    row = deepcopy(sim).apply(law.Opportunity(kind, k, choice))
                    assert row["before"] == row["after"]
    records = []
    for choice in range(5):
        assert (
            deepcopy(sim).apply(law.Opportunity("face", 0, choice))["outcome"]
            == "stable"
        )
    for choice in (0, 2, 4):
        row = sr.accept(sim, law.Opportunity("face", 0, choice))
        assert row["outcome"] == "stable" and row["before"] == row["after"]
        records.append(row["before"])
    assert records[0] == records[1] == records[2]
    return records[0]


def from_prices(sim, sign, payee):
    walk = list(RING if sign == 1 else (4, 3, 2, 1, 0, 4))
    # Consolidate the two halves at the vacancy, using only ring edges.
    for _ in range(2):
        step = -1 if walk[0] == 0 else 1
        for x in range(payee, walk[0], step):
            assert sr.send(sim, x, x + step)
    observed = np.zeros(len(sim.mesh.pair), dtype=int)
    debits = []
    for i, j, moves in zip(walk[:-1], walk[1:], FUND[sign], strict=True):
        for a, b in moves:
            assert sr.send(sim, a, b)
        op = edge(sim, i, j)
        assert sim.load[i] == 0 and sim.load[j] == 1
        row = sr.accept(sim, op)
        assert row["outcome"] == "odd" and sim.load[j] == 0
        # The inference uses no electric answers or noisy work labels.
        before, after = row["before"], row["after"]
        twice_w = sum(before["reserve2"]) - sum(after["reserve2"])
        f = after["load"][0] - before["load"][0]
        assert twice_w in (-2, 2) and f in (-1, 1)
        w = twice_w // 2
        debits.append(w)
        observed[op.index] = (w - 1) * f // 2
    assert sum(debits) == 1 and observed @ observed == 2
    assert np.all(sim.reserve2 == 6) and sim.cycles[:, 0] @ sim.electric == 3 * sign
    return observed, walk, debits


def blank_control(sim, sign):
    # Fresh opening with the same loads and prices. The reference loads and
    # total work budget change. Check an actual distinguishing payment.
    blank = law.ExponentialRepair(sim.load.copy(), *law.graph())
    blank.reserve2[:] = sim.reserve2
    blank.hands[:] = np.eye(5)[4]
    blank.energy2 = blank.total()
    blank.check()
    assert sim.energy2 - blank.energy2 == 4
    rec = plateau(blank)
    assert (
        rec["load"] == sim.load[:5].tolist()
        and rec["reserve2"] == sim.reserve2[:5].tolist()
    )
    i = 0 if sign == 1 else 4
    results = []
    for clone in (deepcopy(sim), blank):
        assert sr.send(clone, i, i + sign)
        if sign == 1:
            assert sr.accept(clone, edge(clone, 0, 1))["outcome"] == "odd"
        op = edge(clone, 1, 2) if sign == 1 else edge(clone, 4, 3)
        row = sr.accept(clone, op)
        results.append(
            [
                row["outcome"],
                (sum(row["before"]["reserve2"]) - sum(row["after"]["reserve2"])) // 2,
            ]
        )
    assert results == [
        ["odd", -1],
        ["insufficient_reserve", 0] if sign == 1 else ["odd", 1],
    ]
    return results


def witness(sim, c, x):
    # An exact support certificate, also valid with independent incidence gains.
    counts = abs(c) @ (x != 0).astype(int)
    residual = c.T @ c @ x
    for k in np.flatnonzero(x == 0):
        f, z = sorted(np.flatnonzero(c[:, k]), key=counts.__getitem__, reverse=True)
        if (counts[f], counts[z]) != (1, 0):
            continue
        (e,) = np.flatnonzero(c[f] * x)
        assert residual[k] == c[f, k] * c[f, e] * x[e] != 0
        # If the first time step is stationary, every free initialization
        # gives this second displacement at unit gain. A changing current fits.
        b1 = np.zeros(len(c), dtype=int)
        b0 = b1 + c @ x
        assert np.array_equal(b0 - c @ x, b1)
        b2 = b1 - c @ x
        assert np.array_equal(x + c.T @ b1, x)
        assert (x + c.T @ b2)[k] == -residual[k]
        assert np.array_equal(x + c.T @ b2 - (-residual), x)
        return dict(
            test_edge=sim.mesh.pair[k].tolist(),
            single_face=int(f),
            empty_face=int(z),
            input_edge=sim.mesh.pair[e].tolist(),
            unit_second_change=int(-residual[k]),
            curl_squared=int(x @ residual),
        )
    raise AssertionError("Missing one-term witness")


def collect():
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert law.OFFER_WEIGHTS == (0.65, 0.25, 0.10) and law.BETA == 1 / 16
    starts = sr.examples()
    sim = starts[0]
    ring_edges = [
        edge(sim, i, j).index for i, j in zip(RING[:-1], RING[1:], strict=True)
    ]
    assert sim.cycles[ring_edges, 0].tolist() == [1, 1, 1, 1, -1]
    trials, inputs = [], []
    for s, start in zip((1, -1), starts, strict=True):
        i = 0 if s == 1 else 4
        for payee in range(5):
            probe = deepcopy(start)
            assert sr.release(probe, payee) == 3 * s
            rec = plateau(probe)
            assert rec["load"][i] == 0 and sum(rec["load"]) == 4
            if i == payee:
                control = blank_control(probe, s)
            x, walk, debits = from_prices(deepcopy(probe), s, payee)
            assert x[probe.face_edges[0]].tolist() == rec["electric"]
            assert np.array_equal(x, probe.electric)
        inputs.append(x)
        trials.append(
            dict(
                sign=s,
                loads=rec["load"],
                walk=walk,
                debits=debits,
                ring_word=(x * sim.cycles[:, 0])[ring_edges].tolist(),
                original_vs_blank=control,
            )
        )
    tests = {}
    assert not (sim.divergence @ sim.cycles).any()
    for name, c, degree in (
        ("pentagons", sim.cycles.T, 5),
        ("triangles", sim.divergence, 3),
    ):
        assert np.all(abs(c).sum(axis=1) == degree) and np.all(abs(c).sum(axis=0) == 2)
        assert np.all(np.isin(c, [-1, 0, 1]))
        tests[name] = [witness(sim, c, x) for x in (*inputs, inputs[0] - inputs[1])]
    weight = F(1, 48) / touch(sim, set(RING))
    assert weight == F(1, 18)
    return dict(
        payees_per_sign=5,
        next_ring_face_weight=str(weight),
        three_ready_lower=(float(weight) * exp(-16 * law.BETA)) ** 3,
        trials=trials,
        test_order=["plus", "minus", "plus_minus_difference"],
        tests=tests,
    )


def verify():
    data = collect()
    if not same(data, json.loads(RECEIPT.read_text())):
        raise ValueError("Plateau wave receipt changed")
    return data


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
