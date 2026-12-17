"""A terminal exchange reading and a source test on the admitted 15 homes."""

import json
from collections import Counter, defaultdict
from fractions import Fraction as Q
from math import log, pi

from flint import arb, ctx

from ..action import hidden_price
from . import eligibility as e
from . import stress

# Indices among paired J=0 fields in signed lexicographic order.
SEPARATE = {0: 6, 8: -6, 24: 1, 30: -3, 38: 2}
SIGN = {2: -2, 12: 3, 40: -1}
BASIS = (0, 2, 4, 8, 12, 24, 30, 38)
ACTIVE = tuple(range(5, 12))
PORTS = {7: ((785, 787), (5, 1), 4), 11: ((790, 796), (4, 5), 3)}


def record(panel, history, homes):
    """Region sees signed comparisons, both incoming loads and own terminal loads."""
    names, edges, _ = panel
    field, incoming, terminal = history
    inside = {i for i, h in enumerate(names) if h in homes}
    return (
        tuple(
            (field[k], incoming[k])
            for k, (a, b) in enumerate(edges)
            if a in inside or b in inside
        ),
        tuple(terminal[i] for i in sorted(inside)),
    )


def initial(panel):
    names, _, rows = panel
    start = {}
    for r in rows:
        for h, q in zip(r["owners"], r["charges_in"], strict=True):
            start.setdefault(h - stress.BASE, q)
    return [start[h] for h in names]


def marks(edges, start, history):
    """One separate two-end copy per cut. Return all sharp diagonal contributions."""
    field, _, terminal = history
    q = start.copy()
    for (a, b), current in zip(edges, field, strict=True):
        q[a] += current
        q[b] -= current
    # The registered fresh opening uses 1 for every positive colour.
    code = list(zip(stress.law.LOADS, stress.law.Q, strict=True))
    word = [code.index(x) for x in zip(terminal, q, strict=True)]
    exchange, electric = [], []
    for k, (a, b) in enumerate(edges):
        enabled = max(terminal[a], terminal[b]) < 2
        exchange.append(int(enabled and word[a] != word[b]))
        electric.append(field[k] ** 2 if enabled else 0)
        if k == 7:
            assert exchange[-1] == int(terminal[a] == terminal[b] == 1)
            if exchange[-1]:
                assert (word[a], word[b], field[k]) == (5, 1, 0)
        if field[4] == 3 and k in (6, 8, 11):
            assert exchange[-1] == int(terminal[a] == terminal[b] == 1)
            if exchange[-1]:
                assert field[k] == 0 and q[a] != q[b]
                if k == 11:
                    assert (word[a], word[b]) == (4, 5)
    return tuple(exchange + electric + [int(field[11] != 0)])


def register():
    panel = stress.panel()
    data = e.histories(panel)
    totals = Counter()
    for (f, _, _), w in data.items():
        totals[f] += w
    pairs = [
        (x, e.partner(x, 1)) for x in sorted(totals) if not x[11] and e.classify(x)
    ]
    assert len(pairs) == 98
    return panel, data, totals, pairs


def variations(data, totals, pairs):
    """Exact signed tangent of unit mass X -> Y, conditional completions fixed."""
    by_field = defaultdict(list)
    for h, w in data.items():
        by_field[h[0]].append((h, Q(w, totals[h[0]])))
    return [{**{h: -u for h, u in by_field[x]}, **dict(by_field[y])} for x, y in pairs]


def projected(masses, read):
    out = Counter()
    for h, w in masses.items():
        out[read(h)] += w
    return {a: v for a, v in out.items() if v}


def mix(tangents, weights):
    return {h: v * k for i, k in weights.items() for h, v in tangents[i].items()}


def response(tangent, readings):
    return tuple(
        sum(v * val for v, val in zip(column, tangent.values(), strict=True))
        for column in zip(*(readings[h] for h in tangent), strict=True)
    )


def swap(k):
    """Probability of a terminal charge change in one isolated active visit."""
    law = stress.law
    edge, labels, _ = PORTS[k]
    sector = law.Sector([edge], dict(zip(edge, labels, strict=True)), [0])
    p = abs(sector.evolve(1)[sector.words.index(labels[::-1])]) ** 2
    assert abs(sector.hamiltonian[0, 0] - pi / 4) < 1e-14
    return float(p)


def from_c(k):
    """Predict one active visit from observer 0's separate three-contact test."""
    panels = json.loads(hidden_price.OUT.read_bytes())["panels"]
    [panel] = [p for p in panels if p["contacts"][-1] == k]
    _, _, j = PORTS[k]
    bounds = []
    with ctx.workprec(128):
        for case in panel["cases"]:
            if not case["profiles"] or case["outward"][-1] != 0:
                continue
            g, chi, field = hidden_price.invert(case["C_inputs"], 1e-9)[2]
            assert field == 0
            w = (g**2 + (j * j * chi / 2) ** 2).sqrt()
            p = (g * w.sin() / w) ** 2
            assert arb(swap(k)) in p
            bounds.append(p)
    return bounds


def other_bin(h):
    f, m, _ = h
    return (((2, 1), 0), ((2, 1), 4), ((1, 1), 0)).index((m[7], f[7]))


def local_bin(h):
    f, m, _ = h
    assert f[4] == 3
    return ((2, 0), (2, -3), (1, 0)).index((m[11][1], f[11]))


def odds(data, condition=lambda f: True):
    counts = Counter()
    for h, w in data.items():
        if h[0][4] == 3 and condition(h[0]):
            counts[local_bin(h)] += w
    return [counts[i] for i in range(3)]


def report():
    panel, data, totals, pairs = register()
    names, edges, _ = panel
    start = initial(panel)
    book = {h: marks(edges, start, h) for h in data}
    for h, v in book.items():
        assert (h[0][4] == 3) == (h[1][11][0] == 1)
        assert (other_bin(h) == 2) == bool(v[7])
        if h[0][4] == 3:
            assert (local_bin(h) == 2) == bool(v[11])
    joint = projected(
        {h: w for h, w in data.items() if h[0][4] == 3},
        lambda h: (other_bin(h), local_bin(h)),
    )
    tangents = variations(data, totals, pairs)
    responses = [response(t, book) for t in tangents]
    for (x, y), t, row in zip(pairs, tangents, responses, strict=True):
        z = e.classify(x)
        assert row[11] == -Q(1, 1 + z)
        assert row[6] + row[8] == Q(4 - z, 3)
        assert row[-1] == 1 and not any(row[16:32])
        assert projected(t, local_bin) == {0: -Q(z, z + 1), 1: Q(1), 2: row[11]}
        # Only three outcome masses on this guard for the 790 register.
        assert Q(totals[x], totals[y]) == Q(z + 1, z)
    controls = {}
    for name, weights in (("separate", SEPARATE), ("sign", SIGN)):
        t = mix(tangents, weights)
        assert all(data[h] > abs(w) for h, w in t.items())  # ±1/16384 feasible
        row = response(t, book)
        ratio = Q(1)
        for i, k in weights.items():
            x, y = pairs[i]
            ratio *= Q(totals[x], totals[y]) ** k
        controls[name] = {
            "indices": list(weights),
            "steps": list(weights.values()),
            "separate_registers_fixed": sum(
                not projected(t, lambda h, n=n: record(panel, h, (n,))) for n in names
            ),
            "entropy_log_argument": str(ratio),
            "exchange_changes": {str(i): str(v) for i, v in enumerate(row[:16]) if v},
            "primary_electric_change": str(row[-1] / 2),
        }
    return {
        "primary_denominator": e.UNIT,
        "joint_7_11": [[joint.get((i, j), 0) for j in range(3)] for i in range(3)],
        "unguarded_7": [projected(data, other_bin)[i] for i in range(3)],
        "guarded_counts": odds(data),
        "split_on_2": [odds(data, lambda f, k=k: f[2] == k) for k in (0, 1)],
        "split_on_10": [odds(data, lambda f, k=k: f[10] == k) for k in (0, 4)],
        "probes": [
            {
                "contact": k,
                "conditional_swap": swap(k),
                "swaps_per_guarded_start": swap(k) / 4,
                "nats_per_swap_fraction": log(1.5) / swap(k),
                "C_predictions": len(from_c(k)),
            }
            for k in PORTS
        ],
        "nats_per_exchange_action": 4 * log(1.5) / pi,
        "checked_pairs": len(pairs),
        "columns": [*ACTIVE, "J"],
        "basis": [
            {
                "index": i,
                "E": list(pairs[i][0]),
                "response": [str(responses[i][k]) for k in (*ACTIVE, -1)],
            }
            for i in BASIS
        ],
        "controls": controls,
    }


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
