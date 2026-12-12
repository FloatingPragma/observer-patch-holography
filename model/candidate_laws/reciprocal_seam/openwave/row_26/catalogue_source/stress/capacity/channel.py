"""A booked writer and an independent electric contact, including all source outcomes."""

from fractions import Fraction as F
from hashlib import sha256
from math import gcd
from pathlib import Path
import json

import numpy as np
from model.candidate_laws.reciprocal_seam.electric import swap_term
from ..budget import read as b, one
from ..total import read as material

HERE = Path(__file__).resolve().parent
BASE = 1360240000
PAIR = material.PAIR
START = BASE + 1221


def launch():
    _, patches, _ = material.price.send.m.source_data()
    patch = next(p for p in patches if p["ids"][:2] == [77348, 77458])
    edges = [(t[0], t[3]) for t in patch["taps"]]
    j = edges.index(PAIR)
    target = patch["ids"].index(77341)
    neighbours = {x for edge in edges if START in edge for x in edge if x != START}
    assert neighbours == {BASE + i for i in (1223, 1229, 1266)}
    assert len(edges) == len(set(edges))
    # The gradient of -1 at 1221 is supported entirely on its three contacts.
    gradient = [F(int(v == START) - int(u == START)) for u, v in edges]
    assert material.price.send.step(patch, gradient)[j] == gradient[j] == 0
    row = [BASE + k for k in (1229, 1226, 1273, 1278, 1266, 1221, 1229)]
    exclude = (
        set(PAIR)
        | {material.A, material.B}
        | set().union(*material.ORIGINAL, *material.MATCHED)
    )
    assert (set(row) | neighbours).isdisjoint(exclude)
    path = list(zip(row, row[1:]))
    word = path + path[-2:0:-1]
    assert len(word) == 10
    first = {i: 5 if i == START else 1 if i in neighbours else 4 for i in row}
    column = [
        int(g == target) - int(f == target)
        for f, g in zip(patch["left"], patch["right"], strict=True)
    ]
    assert sum(map(abs, column)) == 6
    for sign in (1, -1):
        labels = {i: i for i in row}
        stocks = first.copy()
        net = [0] * len(edges)
        for u, v in word[::sign]:
            term = swap_term(stocks[u], stocks[v])
            labels[u], labels[v] = labels[v], labels[u]
            stocks[u], stocks[v] = term.left, term.right
            if (u, v) in edges:
                net[edges.index((u, v))] += term.flux
            else:
                net[edges.index((v, u))] -= term.flux
        assert stocks == first and all(i == k for i, k in labels.items())
        assert net == [sign * a for a in column]
        assert material.price.send.step(patch, net)[j] == F(sign, 171)
    return patch, column, gradient, j


def channel(x, shifts, s, bits=15):
    positions, weights, derivative = b.reference(x, shifts)
    blank = b.folded(s)
    law = np.array([np.roll(blank, i) for i in positions])
    noise = weights @ law
    tangent = derivative @ law
    assert all(noise > 0)
    size = 2**bits
    noise = noise.reshape((-1, size)).sum(axis=0)
    tangent = tangent.reshape((-1, size)).sum(axis=0)
    residue = noise.reshape((-1, 4)).sum(axis=0)
    assert max(abs(tangent.reshape((-1, 4)).sum(axis=0))) < 1e-13
    output = np.tile(residue / (size // 4), size // 4)
    score = np.log(noise / output)
    cap = noise @ score
    slope = tangent @ score
    assert abs(slope - tangent @ np.log(noise)) < 1e-13
    # A restricted, balanced pilot with just two opposite letters.
    plus, minus = np.roll(noise, 68), np.roll(noise, -68)
    marginal = (plus + minus) / 2
    plus_score, minus_score = np.log(plus / marginal), np.log(minus / marginal)
    rate = (plus @ plus_score + minus @ minus_score) / 2
    change = (
        np.roll(tangent, 68) @ plus_score + np.roll(tangent, -68) @ minus_score
    ) / 2
    assert 0 < rate < cap
    assert 0 < cap < np.log(size // 4)
    return dict(
        bits=bits,
        variance=s,
        two_letters=round(float(rate), 11),
        two_slope=round(float(change), 11),
        nats=round(float(cap), 9),
        slope=round(float(slope), 10),
    )


def run():
    patch, word, gradient, j = launch()
    assert tuple(one.route()) == PAIR
    same = (7, 10, 11)
    assert j == 10
    edges = [(patch["taps"][i][0], patch["taps"][i][3]) for i in same]
    assert [i - BASE for i in (edges[0][0], *map(lambda e: e[1], edges))] == [
        1573,
        1594,
        1595,
        1592,
    ]
    assert [e[0] for e in edges[1:]] == [e[1] for e in edges[:-1]]
    assert len({(patch["left"][i], patch["right"][i]) for i in same}) == 1
    assert all(set(PAIR).isdisjoint(k) for k in [*material.ORIGINAL, *material.MATCHED])
    raw = (b.HERE / "one.json").read_bytes()
    body = json.loads(raw)
    assert body["manifest_sha256"] == b.r.PIN
    assert body["contact"] == list(PAIR)
    step = b.UNITS * material.price.send.step(patch, word)[j]
    assert step == F(68, 57) and gcd(step.numerator, b.COUNT) == 4
    orders = list(range(-4096, 4096))
    assert {int(57 * m * step) % b.COUNT for m in orders} == set(range(0, b.COUNT, 4))
    assert sum(a * c for a, c in zip(gradient, word, strict=True)) == 0
    peak = (4096 * 57) ** 2 * sum(y * y for y in word) / F(36)
    assert peak == 9084862464
    data = {}
    _, potentials = material.patch()
    for trial, menu in [("original", material.ORIGINAL), ("matched", material.MATCHED)]:
        shifts = [potentials(c)[PAIR] + v for c in menu for v in (0, F(-1, 3))]
        assert all((shifts[i] - shifts[i + 1]) * b.UNITS == 68 for i in (0, 2, 4))
        if trial == "original":
            assert shifts == list(map(F, body["shifts"]))
        data[trial] = {"shifts": list(map(str, shifts))}
        for name, x in [
            ("cross", (-1, 0, 1)),
            ("reverse", (1, 0, -1)),
            ("independent", (2, -3, 1) if trial == "original" else (1, -2, 1)),
        ]:
            estimates = [channel(x, shifts, s) for s in (6, 8, 10)]
            if trial == "original" and name == "cross":
                for reading, src in zip(
                    estimates, body["directions"][name]["examples"], strict=True
                ):
                    assert abs(reading["slope"] + src["readout"]) < 1e-10
            if name == "cross":
                estimates.extend(channel(x, shifts, 8, bits) for bits in [14, 12, 10])
            data[trial][name] = estimates
    return dict(
        manifest_sha256=b.r.PIN,
        one_sha256=sha256(raw).hexdigest(),
        sender=77341,
        receiver=list(PAIR),
        equivalent_pairs=list(map(list, edges)),
        bins_per_loop=str(step),
        sender_levels=len(orders),
        peak_quadratic_work=str(peak),
        rates=data,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable the exact checks")
    print(json.dumps(run(), indent=2))
