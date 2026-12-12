"""Registered primary, writers and reversible receiver. All prices are exact."""

from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path

import sympy as sp

from ....electric import CHARGE_THIRDS, repair_terms
from ...row_30.collective_response import geometry
from ..mobile_response import circuits as c

HERE = Path(__file__).resolve().parent
PRICES = HERE / "records.json"
# A exchanges endpoints through the birth. The two placement routes for
# B access the ends from outside, missing that bond even during clearance.
WRITER = [
    1557806904,
    1557806856,
    1557806859,
    1557806857,
    1557806150,
    1557806151,
    1557806148,
]
PROBE = [
    1557806171,
    1557806168,
    1557806192,
    1557806148,
    1557806856,
    1557806859,
    1557806857,
    1557806150,
]
CLEAR = [1557806192, 1557806148, 1557806151]
PAIR = (PROBE[-1], CLEAR[-1])


def exchange(labels, field, path):
    c.work.shift(labels, field, path)
    c.work.shift(labels, field, path[-2::-1])


def probe(labels, field):
    """B's setup costs are outside the bracketed meter operation."""
    ls, fs = labels.copy(), field.copy()
    for p in (PROBE, CLEAR):
        exchange(ls, fs, p)
    assert [ls[x] for x in PAIR] == [1, 0] and fs[PAIR] == field[PAIR]
    before = c.work.energy(fs)
    c.work.shift(ls, fs, PAIR)
    work = c.work.energy(fs) - before
    c.work.shift(ls, fs, PAIR[::-1])
    for p in (CLEAR, PROBE):
        exchange(ls, fs, p)
    assert ls == labels and fs == field
    assert 18 * work == 1 - 2 * field[PAIR]
    return work


def power(word, empty=False):
    """Apply the unperturbed and driven exchanges, then undo the writer."""
    rows = []
    for j, (ls, fs) in enumerate(word):
        prices = []
        for write in (False, True):
            labels, field = ls.copy(), fs.copy()
            if write:
                exchange(labels, field, WRITER)
                assert labels == ls | {WRITER[0]: 0, WRITER[-1]: 1}
            assert field[PAIR] == fs[PAIR] - int(write)
            prices.append((c.work.energy(field), probe(labels, field)))
            c.work.shift(labels, field, PAIR)
            if write:
                exchange(labels, field, WRITER)
            assert (labels, field) == word[0 if empty else 1 - j]
        assert prices[1][1] - prices[0][1] == F(1, 9)
        rows.append([fs[PAIR], *prices[0], *prices[1]])
    return [[str(x) for x in row] for row in rows]


def collect():
    chart = c.rim.load_chart()
    assert chart.source == PAIR and chart.initial[PAIR[1]] == 6
    assert chart.initial[PROBE[0]] == chart.initial[WRITER[0]] == 1
    wire = json.loads(c.WIRING.read_bytes())
    assert all(e["rank"] > 0 for e in wire["edges"])
    edges, _, sites, divergence, boundary = geometry(wire)
    d = divergence[:-1, :]
    green = d.T * (d * d.T).inv()
    assert list(edges) == list(chart.edges) and tuple(sites) == chart.sites
    assert boundary.T * green == sp.zeros(len(chart.faces), len(sites) - 1)
    potentials = [F(x) for x in green.row(chart.edges.index(PAIR))] + [F()]

    def flux(labels):
        q = [CHARGE_THIRDS[labels[p]] for p in sites]
        assert sum(q) == 0
        return sum(a * b for a, b in zip(q, potentials, strict=True))

    def gradient(ls):
        q = [CHARGE_THIRDS[ls[p]] for p in sites]
        f = dict(zip(edges, map(F, green * sp.Matrix(q[:-1])), strict=True))
        assert f[PAIR] == flux(ls)
        div = dict.fromkeys(sites, F())
        for (a, b), z in f.items():
            div[a] += z
            div[b] -= z
        assert list(div.values()) == q
        return f

    def words(ls, fs, empty):
        a, b = PAIR
        out = {}
        terms = []
        for t in repair_terms(ls[a], ls[b], fs[PAIR]):
            key = t.left
            w = ls | {a: t.left, b: t.right}, fs | {PAIR: t.flux}
            assert w == out.setdefault(key, w)
            terms.append([key, list(t.collar) if t.collar else None, str(t.amplitude)])
        assert sorted(out) == ([0] if empty else [4, 5])
        return [out[k] for k in sorted(out)], terms

    spare = sorted(
        p
        for p, tag in chart.initial.items()
        if tag == 0 and p not in (*PAIR, CLEAR[0], WRITER[-1])
    )
    assert len(spare) == 7
    placements = []
    for neg in spare:
        for extra in combinations([p for p in spare if p != neg], 3):
            stock = chart.initial | {neg: 5} | dict.fromkeys(extra, 1)
            placements.append((flux(stock), neg, *extra))
    placements.sort()
    assert len(placements) == 140
    (matched,) = [p for p in placements if p[0] == F(3, 2)]
    cases = []
    for name, item in (
        ("original", None),
        ("matched", matched),
        ("low", placements[0]),
    ):
        stock = chart.initial.copy()
        if item is not None:
            stock[item[1]] = 5
            stock.update(dict.fromkeys(item[2:], 1))
        f = gradient(stock)
        if item is None:
            assert tuple(f.values()) == chart.gradient
        actual, strict = words(stock, f, False)
        # Move the initial charge into a vacant exterior single on an
        # independently balanced copy. The writer and B remain available.
        idle = next(p for p in spare if not stock[p])
        blank = stock | {PAIR[1]: 0, idle: 5}
        vac, quiet = words(blank, gradient(blank), True)
        cases.append(
            dict(
                name=name,
                pre=str(f[PAIR]),
                labels=[stock[p] for p in sites],
                strict=strict,
                costs=power(actual),
                parked_lower=idle,
                quiet=quiet,
                blank_costs=power(vac, True),
            )
        )
    return dict(
        manifest_sha256=c.inputs()["manifest_sha256"],
        wiring_sha256=c.digest(c.WIRING),
        plan_sha256=c.digest(HERE / "DESIGN.md"),
        paths=[WRITER, PROBE, CLEAR],
        sites=list(sites),
        transfer=list(map(str, potentials)),
        preflux_lower_and_three_colours=[[str(z), *ids] for z, *ids in placements],
        cases=cases,
    )
