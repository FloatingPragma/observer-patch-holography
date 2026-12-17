"""Two local exchange clocks on roster 204. The survey uses the negative pilot only."""

import csv
import json
from hashlib import sha256
from math import hypot, pi, sin
from pathlib import Path

import numpy as np
from scipy.linalg import expm

from ...... import dynamics as law
from ......openwave.world import fork

HERE = Path(__file__).resolve().parent
A, B, C, D, E = range(5)
NAMES = "ABCDE"
EDGES = fork.EDGES
G = pi / 4

# Guard after the pilot's first E question and just before the selected edge.
# Entries in outside/inside order. Each letter denotes measured post-balance stock.
# The charged pilot at EA is read before its first activation.
PREP = {
    (0, 4): ("A", "B"),
    (0, 5): ("C", "D"),
    (1, 4): ("A", "B"),
    (1, 5): ("C", "D"),
    (2, 4): ("A", "B"),
    (2, 5): ("C", "B"),
    (3, 4): ("C", "B"),
    (3, 5): ("A", "B"),
}


def rate(label):
    return hypot(G, law.Q[label] ** 2 / 216)


def model(label, n, t=1):
    w = rate(label)
    return (G / w * sin(n * w * t)) ** 2


def name(edge):
    return "".join(NAMES[i] for i in edge)


def registered():
    data = fork.registration()
    fork.primary()
    roster = HERE.parent / "transverse/forks.csv"
    with roster.open() as f:
        row = next(r for r in csv.DictReader(f) if int(r["roster"]) == 204)
    assert tuple(int(row[h]) for h in "ABCD") == fork.HOMES[:4]
    return {
        "manifest": data["manifest"],
        "roster": 204,
        "neighbourhood_sha256": sha256(fork.DATA.read_bytes()).hexdigest(),
        "homes": dict(zip(NAMES, fork.HOMES, strict=True)),
    }


def tree(source):
    labels = {h: (4 if h == source else 5 if h == E else 0) for h in range(5)}
    f = law.Sector(EDGES, labels, (0,) * 4)
    assert f.layers == ((0,), (1,), (2, 3))
    gates = [expm(-1j * f._generator(a)) for a in f.layers]
    return f, gates


def support(source, stop):
    """Sum both first E answers. Stop with a sharp question on all five stocks."""
    f, gates = tree(source)
    v = f.launch()[:, None]
    for j in range(stop):
        v = gates[j] @ v
        if j == 0:
            at_e = np.array([w[E] == 5 for w in f.words])[:, None]
            v = np.hstack([v * at_e, v * ~at_e])
    return [
        (w, fields, p)
        for w, fields, p in zip(
            f.words, f.fluxes, np.sum(abs(v) ** 2, axis=1), strict=True
        )
        if p > 1e-14
    ]


def comparison(index, label, side):
    a, b = EDGES[index]
    letter = PREP[index, label][side]
    start = NAMES.index(letter)
    assert int(start in (B, D)) == side
    stop = 3 if index == 0 and label == 4 else min(index, 2)
    prob = 0
    for word, links, p in support(start, stop):
        if {word[a], word[b]} != {0, label}:
            continue
        prob += p
        f = law.Sector([(a, b)], {a: word[a], b: word[b]}, [links[index]])
        assert len(f.words) == 2
        assert abs(abs(f.electric[1] - f.electric[0]) - law.Q[label] ** 2 / 108) < 1e-14
        first, second, held = [abs(f.evolve(n)[1]) ** 2 for n in (1, 2, 3)]
        u = expm(-1j * f.hamiltonian)
        marked = (abs(u) ** 2 @ abs(u) ** 2)[1, 0]
        # The marked copies resolve a change at either visit, not only the endpoint.
        paths = abs(u) ** 2 * abs(u[:, 0][None, :]) ** 2
        assert abs(paths[:, 1].sum() - first) < 1e-14
        assert abs(paths[1, 0] + paths[0, 1] - first) < 1e-14
        assert abs(paths[1, :].sum() - marked) < 1e-14
        for n, z in enumerate([first, second, held], 1):
            assert abs(z - model(label, n)) < 2e-14
        assert abs(held - first * (3 - 4 * first * (rate(label) / G) ** 2) ** 2) < 2e-14
        assert abs(marked - 2 * first * (1 - first)) < 2e-14 and second - marked > 0.49
    assert prob > 0
    return {
        "post_balance": letter,
        "after_layers": stop,
        "acceptance": round(float(prob), 12),
    }


def joint(letter):
    # Both arms on the complete five-home tree. Read the stock at first AC and BD.
    # Outside C and inside B -> neutral AC, charged BD. Inside D -> opposite roles.
    start = NAMES.index(letter)
    s, gates = tree(start)
    out = gates[2] @ gates[1] @ gates[0] @ s.launch()
    # Each included branch has E empty. A first E question changes no such probability.
    table = np.zeros((2, 2))
    for word, p in zip(s.words, abs(out) ** 2, strict=True):
        pilot, neutral = word.index(5), word.index(4)
        if pilot not in ((A, C) if start == D else (B, D)):
            continue
        if neutral not in ((B, D) if start == D else (A, C)):
            continue
        neutral_moved = neutral != (A if start == B else start)
        pilot_moved = pilot in (C, D)
        table[int(neutral_moved), int(pilot_moved)] += p
    accepted = table.sum()
    p = model(5, 1)
    assert abs(accepted - (p * (1 - p) if start == D else p**2)) < 1e-13
    table /= accepted
    assert np.max(abs(table - np.outer([0.5, 0.5], [1 - p, p]))) < 1e-13
    return {
        "acceptance": round(float(accepted), 12),
        "joint": np.round(table, 12).tolist(),
    }


def run():
    data = registered()
    data["cuts"] = {
        name(EDGES[e]) + str(z): [comparison(e, z, k) for k in range(2)]
        for e, z in PREP
    }
    data["coincidences"] = {h: joint(h) for h in "CBD"}
    data["predictions"] = {}
    for label in (4, 5):
        p = model(label, 1)
        data["predictions"][str(label)] = {
            "one_two_three": [model(label, n) for n in (1, 2, 3)],
            "two_marked": 2 * p * (1 - p),
            "first_and_second_separate_switch_rates_marked": [p, p],
            "one_repeat_alias": 1 + pi / rate(label),
        }
    m = min(range(1, 10001), key=lambda m: abs(model(5, 1, 1 + 4 * m) - model(5, 1)))
    data["long_control"] = {
        "exposure": 1 + 4 * m,
        "max_error_through_third": max(
            abs(model(z, n, 1 + 4 * m) - model(z, n)) for z in (4, 5) for n in (1, 2, 3)
        ),
    }
    return data


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
