"""Changing only the order of two funded holds before the two-unit release."""

import json

import numpy as np
from flint import acb_mat, arb, ctx

from ... import candidate as law
from ...quantum.instrument import Branch, event, pair_branches
from . import after_pair, conjugate_check, tetrahedron, timed_pair

PATCH = {0, 1, 2, 3, 4}
MATCH = {
    "AB": "AB",
    "BA": "BA",
    "long": "A" * 13 + "B" * 13,
    "half": "A" * 7 + "B" * 6 + "A" * 6 + "B" * 7,
    "cycle": "A" * 7 + "B" * 12 + "A" * 6 + "B",
    "other": "A" * 13 + "B",
}
P, Q = np.exp((law.GAMMA - np.array([3, 3.5])) / 16)
check = tetrahedron.check


def opening(s, ray):
    load = np.ones(20, int)
    load[0] += s
    load[2] -= s
    z = law.ExponentialRepair(load, *law.graph())
    z.hands[:] = np.eye(5)[4]
    z.hands[0] = np.eye(5)[ray]
    z.reserve2[:] = 6
    z.reserve2[[0, 1, 3, 4]] = 7
    z.energy2 = z.total()
    z.check()
    return z


def address_mass():
    sim = opening(1, 4)

    def slots(homes):
        return sum(
            w
            for op, w in timed_pair.SLOTS.items()
            if homes.intersection(sim.actors(op))
        )

    assert slots(PATCH) == 450
    marker = sum(
        w for op, w in timed_pair.SLOTS.items() if op.kind == "face" and op.index == 0
    )
    assert marker == 25
    suffix = {
        "x": event(sim, (0, 4), 0),
        "y": event(sim, (2, 3), 1),
        "r": event(sim, (1, 2), 0, "reserve"),
        "t": event(sim, (3, 4), 0),
    }
    # The only causal constraint before t is r < y.
    mass = 0.0
    for word in ("xryt", "rxyt", "ryxt"):
        bound = []
        weight = 2  # both strict settings
        for i, label in enumerate(word):
            pending = set().union(
                *(sim.actors(suffix[next_label]) for next_label in word[i:])
            )
            bound.append(slots(pending))
            weight *= timed_pair.SLOTS[suffix[label]]
        assert bound == [450, 420, 335, 250] and weight == 2 * 13**2 * 26
        mass += weight / np.prod(bound)
    return mass * marker / slots(PATCH)


def native(s, ray, name, order, wait):
    sim = opening(s, ray)
    likelihood = 1.0

    def act(op, outcome, tag=False):
        nonlocal likelihood
        if wait:
            for mask in ((0, 1), (1, 0), (1, 1)):
                row, bits = sim.compare(op, Branch(mask))
                assert row["outcome"] == "waiting"
                likelihood *= np.prod(
                    [r["probabilities"][i] for r, i in zip(bits, mask, strict=True)]
                )
        row, answers = sim.compare(op, Branch((0, 0, 0, 4) if tag else (0, 0)))
        assert row["outcome"] == outcome
        for k in answers[:2]:
            likelihood *= k["probabilities"][0]
        if tag:
            likelihood *= answers[-1]["probabilities"][4]
        return answers

    for a in MATCH[name]:
        act(event(sim, (0, 1 if a == "A" else 4), int(s > 0)), "odd")
        assert sim.load[0] == 1 + s
    # One representative marker. Its outcome changes no price or relative phase.
    marker = law.Opportunity("face", 0, 2)
    row, answers = sim.compare(marker, Branch((0,) * 5))
    assert row["outcome"] == "stable"
    check(np.prod([a["probabilities"][0] for a in answers]), P * Q**4)
    for label in order:
        if label == "r":
            act(event(sim, (1, 2), 0, "reserve"), "transferred")
            if name == "other":
                for _ in range(12):
                    act(event(sim, (2, 3), int(s < 0)), "odd")
        elif label == "x":
            a = act(event(sim, (0, 4), int(s < 0)), "odd", True)
            check(a[-1]["probabilities"][4], 1)
        else:
            assert label == "y"
            a = act(event(sim, (2, 3), int(s > 0)), "odd", True)
            check(a[-1]["probabilities"][4], abs(timed_pair.turn(5, s)[4, 4]) ** 2)
    assert np.all(sim.reserve2 == 6)
    v = np.kron(*sim.hands[[3, 4]])
    answers = []
    for t in (-s, s):  # signed sense at 4
        op = event(sim, (3, 4), int(t < 0))
        hist = np.zeros((2, 2))
        for key, k in pair_branches(sim, op)[0].items():
            if key[:2] == (0, 0):
                hist[int(key[-2] == 4), int(key[-1] == 4)] += np.linalg.norm(k @ v) ** 2
        check(hist.sum(), P**2)
        answers.append(hist / P**2)
    act(op, "strict")
    assert np.all(sim.load == 1) and tuple(np.flatnonzero(sim.reserve2 != 6)) == (3, 4)
    assert np.flatnonzero(abs(sim.cycles.T @ sim.electric) > 2).tolist() == [0]
    return np.array(answers), likelihood


def independent(s, ray, name):
    # Port 1 is axis 0 in the calibration dictionary, port 5 is axis 1.
    with ctx.workprec(160):
        p = conjugate_check.pulses()
        a = acb_mat([[int(ray == 3)], [int(ray == 4)]])
        b = acb_mat([[0], [1]])
        for symbol in MATCH[name]:
            a = p[int(symbol == "B"), s] * a
        if name == "other":
            for _ in range(12):
                b = p[1, -s] * b
        a = p[1, -s] * a
        b = p[1, s] * b
        result = []
        for t in (-s, s):
            x = abs((p[0, t] * a)[1, 0]) ** 2
            y = abs((p[0, -t] * b)[1, 0]) ** 2
            if ray == 4 and t == -s:
                if name in ("AB", "long", "cycle", "other"):
                    assert abs(1 - x) < arb("1e-35")
                elif name == "half":
                    assert 1 - x > arb(".612" if s == 1 else ".286")
                else:
                    assert 1 - x > arb("0.011")
            result.append([[float(i * j) for j in (1 - y, y)] for i in (1 - x, x)])
        return np.array(result)


def error_bounds(n, threshold, low, high):
    """Report the second order on reaching threshold misses in n copies."""

    def below(p):
        p = arb(p)
        term = (1 - p) ** n
        total = term
        for k in range(1, threshold):
            term = term * (n - k + 1) * p / (k * (1 - p))
            total += term
        return total

    # Monotone coupling allows any independent mix of the two sign assignments.
    with ctx.workprec(160):
        bounds = [1 - below(low), below(high)]
        assert all(0 < a < arb(".01") for a in bounds)
        return [float(a) for a in bounds]


def blind(data, tag):
    """Read only a local clock or first payment. No displaced-tag cut."""
    _, err = after_pair.stopped_bound()
    assert err < 0.0004 and after_pair.TICKS == 6144
    assert 0.98148 < tag < 0.98149
    # The previously displaced single at 2 is T with this small probability.
    extra = (1 - tag) / 2
    for arm in data.values():
        a, b = arm["long"], arm["half"]
        assert (1 - a["tag"]) / 2 + 0.0004 < 0.063
        assert (1 - b["tag"]) / 2 - 0.0004 > 0.238
        # Uniform envelopes include timing calibration and rounding errors.
        assert (1 - extra) * (a["first"] - 1e-8) + extra / np.e > 0.8200
        assert (1 - extra) * (b["first"] + 1e-8) + extra < 0.8048
    return dict(
        clock=error_bounds(96, 14, ".063", ".238"),
        first=error_bounds(16000, 3002, ".1800", ".1952"),
    )


def verify():
    if not __debug__:
        raise RuntimeError("Enable assertions")
    factor = address_mass()
    tag = abs(timed_pair.turn(5, 1)[4, 4]) ** 2
    weights = {
        k: float(factor * (13 * Q**2 / 450) ** k * P**3 * Q**5 * tag) for k in (2, 26)
    }
    tables = np.array([timed_pair.solve(k)[0] for k in ("first", "ticks")])
    sector = np.array([[0.5, 0.5], [0, 1]])
    result = {}
    for s in (1, -1):
        data = {}
        histories = {}
        for name in MATCH:
            primary = independent(s, 4, name)
            mixed = (primary + independent(s, 3, name)) / 2
            pair = primary.mean(axis=0)
            rates = np.einsum("ij,kij->k", sector.T @ pair @ sector, tables)
            data[name] = dict(
                zero=float(primary[0, 0].sum()),
                tag=float(pair[1].sum()),
                first=float(rates[0]),
                ticks=float(rates[1]),
            )
            for i, (order, wait) in enumerate(
                (("xry", False), ("rxy", True), ("ryx", False))
            ):
                observed, prob = native(s, 4, name, order, wait)
                check(observed, primary)
                if i == 0:
                    alt, mass = native(s, 3, name, order, wait)
                    check((alt + observed) / 2, mixed)
                    check(mass, prob)
                size = 2 if name in ("AB", "BA") else 26
                base = histories.setdefault((size, i), (mixed, prob))
                check(mixed, base[0])
                check(prob / base[1], 1)
                if not wait:
                    check(prob / (Q ** (2 * size + 5) * P**3 * tag), 1)
        for key in ("long", "cycle", "other"):
            check(list(data[key].values()), list(data["AB"].values()))
        assert data["half"]["first"] < data["long"]["first"] - 0.019
        assert data["half"]["ticks"] > data["long"]["ticks"] + 0.03
        result[str(s)] = data
    return dict(weights=weights, arms=result, errors=blind(result, tag))


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
