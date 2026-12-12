"""Separate stationary and radiative field work by reversing the probe."""

import argparse
import cmath
from fractions import Fraction as F
from itertools import combinations
import json
from pathlib import Path

import sympy as sp

from ...receipts import check_readings
from ..opening import measure as opening

t = opening.t
OUT = Path(__file__).with_name("readings.json")
SUPPLIERS = (1, 5, 6)
PATHS = (
    (0, 1),
    (0, 5),
    (0, 6),
    (1, 0, 5),
    (1, 0, 6),
    (5, 0, 6),
    (2, 1),
    (2, 1, 0, 5),
    (2, 1, 0, 6),
)
RING = (0, 1, 2, 3, 4, 5, 0)


def name(i, j):
    return str(min(i, j)) + str(max(i, j))


def xy(row):
    x, y = row
    return complex(2 * x - 1, 1 - 2 * y)


def half_angle(pair):
    a, b = map(xy, pair)
    if min(abs(a), abs(b)) < 1e-8:
        raise ValueError("Unresolved contrast")
    return -cmath.phase(a * b) / 2


def decode(bank):
    # Inputs are probabilities, signed writes and the clock convention only.
    gain = half_angle(bank["loop"]) / 54
    if not 0 < gain < 0.018:
        raise ValueError("Pulse outside calibrated branch")
    distances = {
        key: row["write_squared"] - half_angle(row["xy"]) / gain
        for key, row in bank["pairs"].items()
    }

    def price(site):
        terms = [site, *SUPPLIERS]
        total = sum(distances[name(i, j)] for i, j in combinations(terms, 2))
        here = sum(distances[name(site, k)] for k in SUPPLIERS)
        return 3 * gain * (here / 4 - total / 16)

    return gain, price(0), price(2)


def held_difference(pair):
    a, b = map(xy, pair)
    if min(abs(a), abs(b)) < 1e-8:
        raise ValueError("Unresolved contrast")
    return -1.5 * cmath.phase(a * b.conjugate())


class Instrument:
    def __init__(self, source, mask):
        self.links, c, A = opening.chart(source, mask)
        self.configure(c, A)

    def configure(self, c, A):
        sites = sorted({x for e in self.links for x in e})
        self.sites = sites
        paths = [
            [(r, int(c[r, s])) for r in range(c.rows) if c[r, s]] for s in range(c.cols)
        ]
        self.chart = t.phase.FieldChart(sites, self.links, paths, list(A.diagonal()))
        self.vac = t.phase.Vacuum(self.chart)
        D = sp.Matrix(
            [[int(x == i) - int(y == i) for x, y in self.links] for i in sites[:-1]]
        )
        self.lift = D.T * (D * D.T).inv(method="DM")
        self.bias = tuple(int(x) for x in c[:, 0])

    def prepare(self, lower, colours):
        stocks = {x: 0 for x in self.sites}
        stocks[t.SITES[lower]] = 5
        for v in colours:
            stocks[t.SITES[v]] = 1
        q = [t.Q[x] for x in stocks.values()]
        assert sum(q) == 0
        g = tuple(map(F, self.lift * sp.Matrix(q[:-1])))
        assert not any(self.chart.curl(g))
        return stocks, g

    def exchange(self, path, colours):
        stock, g = self.prepare(path[0], colours)
        target = stock.copy()
        a, b = t.SITES[path[0]], t.SITES[path[-1]]
        target[a], target[b] = target[b], target[a]
        side = list(zip(path, path[1:]))
        if a != b:
            side += side[-2::-1]
        w = [0] * len(self.links)
        for i, j in side:
            x, y = t.SITES[i], t.SITES[j]
            term = t.swap_term(stock[x], stock[y])
            stock[x], stock[y] = term.left, term.right
            w[self.links.index((min(x, y), max(x, y)))] += (
                1 if x < y else -1
            ) * term.flux
        assert target == stock
        return g, tuple(w)

    def arm(self, g, w, bias=0, delta=F(0)):
        late, early = [(w, 1)], [(w, 0)]
        base = tuple(v + bias * u for v, u in zip(g, self.bias, strict=True))
        k = t.phase.phase_kappa(self.chart, base, late, early)
        assert k == t.phase.phase_kappa_from_records(self.chart, base, late, early)
        v = self.vac.visibility(self.chart, late, early, 18)
        phase = k / 18 - delta / 3
        return [round(float(p), 13) for p in t.phase.reading(v, float(phase))]

    def pair(self, path, colours, bias=0, extra=F(0), mismatch=0):
        opposite = [path[0] if p == path[-1] else p for p in colours]
        a, u = self.exchange(path, colours)
        b, v = self.exchange(path[::-1], opposite)
        assert u == tuple(-x for x in v)
        return [
            self.arm(a, u, bias, extra),
            self.arm(b, v, bias + mismatch, -extra),
        ], sum(x * x for x in u)

    def bank(self, bias=0, site_cost=F(0), miss=False):
        loop, amount = self.pair(RING, (6, 8, 10), bias)
        assert amount == 54
        rows = {}
        for path in PATHS:
            i, j = path[0], path[-1]
            if i in SUPPLIERS:
                colours = [0] + [k for k in SUPPLIERS if k != i]
            else:
                colours = SUPPLIERS
            trial = site_cost * (j - i)
            pair, amount = self.pair(
                path, colours, bias, trial, int(miss and path == (0, 1))
            )
            assert amount == 16 * (len(path) - 1)
            rows[name(i, j)] = dict(path=list(path), write_squared=amount, xy=pair)
        return dict(loop=loop, pairs=rows)


def measure(source, mask):
    setup = Instrument(source, mask)
    bank = setup.bank()
    gain, start, end = decode(bank)
    prediction = end - start
    held, amount = setup.pair((0, 1, 2), SUPPLIERS)
    assert amount == 18
    price = held_difference(held)
    assert abs(price - prediction) < 1e-10
    first, last = [setup.prepare(i, SUPPLIERS)[1] for i in (0, 2)]
    W = [sum(v * v for v in g) / 36 for g in (first, last)]
    assert abs(start - W[0]) < 1e-10 and abs(end - W[1]) < 1e-10
    g, a, b = decode(setup.bank(bias=3, site_cost=F(1, 12)))
    assert max(abs(g - gain), abs(a - start), abs(b - end)) < 1e-10
    _, bad, _ = decode(setup.bank(miss=True))
    assert abs(bad - start) > 1e-3
    offset, _ = setup.pair((0, 1, 2), SUPPLIERS, extra=F(1, 12))
    assert abs(held_difference(offset) - prediction - F(1, 12)) < 1e-10
    return dict(
        mask=mask,
        bank=bank,
        calibrated_gain=round(gain, 12),
        estimated=[round(start, 11), round(end, 11)],
        stationary=list(map(str, W)),
        predicted_gap=round(prediction, 11),
        held=held,
        measured_gap=round(price, 11),
        common_incident_and_site_offsets=[round(a, 11), round(b, 11)],
        mismatch_start=round(bad, 11),
        receiver_only=offset,
        receiver_only_gap=round(held_difference(offset), 11),
    )


def run(source):
    return dict(
        release=t.native.RELEASE,
        run=t.native.RUN,
        manifest_sha256=t.native.MANIFEST,
        sites=t.SITES,
        colour_sites=[t.SITES[k] for k in SUPPLIERS],
        preparations=[measure(source, i) for i in (0, 1, 63)],
        single_rest_energy=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise SystemExit("Enable assertions")
    source = opening.archive(args.collider)
    assert source == json.loads(opening.OUT.read_text())["source"]
    body = json.dumps(run(source), indent=2) + "\n"
    if args.write:
        OUT.write_text(body)
    check_readings(json.loads(body), json.loads(OUT.read_bytes()))
    print("Checked reciprocal phases, three held deliveries and control prices.")
