"""Stationary interaction from matched visits. Static work is checked only after decoding."""

import argparse
from cmath import exp, phase
from hashlib import sha256
import json
from math import sqrt
from pathlib import Path
import subprocess

import sympy as sp

from .. import measure as enclosure
from ..pair import measure as p

HERE = Path(__file__).resolve().parent
OUT = HERE / "readings.json"
N = p.native
R = sp.Rational
PATHS = [
    [0, 1, 2, 8],
    [1, 2],
    [5, 0, 1, 2],
    [6, 0, 1, 2],
    [2, 8],
]
COEFF = [-3, 1, 1, 1, 3]


def transposition(path):
    forward = list(zip(path, path[1:]))
    return forward + forward[-2::-1]


class Chart:
    def __init__(self, sites, edges, faces, c):
        self.sites, self.edges, self.faces, self.c = sites, edges, faces, c
        self.d = sp.Matrix(
            [[int(i == a) - int(i == b) for a, b in edges] for i in range(len(sites))]
        )
        assert not any(self.d * c) and c.rank() + self.d.rank() == len(edges)
        self.trials, self.results = [], []

    def vector(self, path):
        pairs = list(zip(path, path[1:]))
        v = sp.Matrix([pairs.count(e) - pairs.count(e[::-1]) for e in self.edges])
        assert v.dot(v) == len(pairs)
        return v

    def shot(self, word, e, steps):
        labels = word.copy()
        field = e.copy()
        for x, y in steps:
            t = N.swap_term(labels[x], labels[y])
            labels[x], labels[y] = t.left, t.right
            field += t.flux * self.vector([x, y])
        self.trials.append(
            dict(
                edges=self.edges,
                faces=self.faces,
                initial=list(map(str, e)),
                word=word,
                steps=steps,
            )
        )
        b = sp.zeros(self.c.cols, 1)
        waits = []
        for _ in range(4):
            assert self.d * field == sp.Matrix([N.Q[k] for k in labels])
            waits.append(field)
            b = b - self.c.T * field / 3
            field = field + self.c * b / 3
        self.results.append(
            dict(labels=labels, waits=[list(map(str, x)) for x in waits])
        )
        return labels, waits

    def check(self, collider):
        if collider:
            raw = subprocess.check_output(
                ["node", HERE / "check.mjs", collider],
                input=json.dumps(self.trials).encode(),
            )
            assert json.loads(raw) == self.results


def setup():
    pair = json.loads(p.OUT.read_bytes())["apparatus"]
    sites = pair["sites"]
    assert sites == p.SITES and pair["stocks"] == p.START
    assert pair["edges"] == [[sites[x], sites[y]] for x, y in p.EDGES]
    ring = Chart(sites, p.EDGES, [list(range(6))], p.C)
    source = json.loads(enclosure.support.OUT.read_bytes())["source"]
    faces, edges, owners, _, c, _, cut = enclosure.aperture(source, False)
    labels = enclosure.labels(source, owners, cut, "home")
    ix = owners.index
    lead = Chart(
        [enclosure.BASE + x for x in owners],
        [(ix(x), ix(y)) for x, y in edges],
        [[ix(x) for x in face] for face in faces],
        c,
    )
    return ring, lead, source, [labels[x] for x in owners]


def phase_record(chart, e, early, d):
    # Phase from the two branches of the one-record electric factor.
    phi = (e.dot(e) - early.dot(early)) / 108
    # One positive mode with eigenvalue 6 and frequency sqrt(5).
    var = 9 * float(chart.c.dot(early - e)) ** 2 / sqrt(5)
    z = exp(-var / (2 * 54**2) + 1j * float(phi))
    hits = [round((1 - w) / 2, 14) for w in (z.real, z.imag)]
    return dict(write=d, phase=str(phi), exchanged=hits)


def clock(chart, word, e, path):
    """One early/late comparison. Preserve both exits at both analyser phases."""
    after, frames = chart.shot(word, e, transposition(path))
    x = path[0]
    d = N.Q[after[x]] - N.Q[word[x]]
    assert d and frames[0] - e == d * chart.vector(path)
    assert all(after[k] == word[k] for k in path[1:-1])
    return phase_record(chart, e, frames[0], d)


def angle(bill, from_hits):
    if not from_hits:
        return R(bill["phase"])
    x, y = bill["exchanged"]
    z = complex(1 - 2 * x, 1 - 2 * y)
    assert abs(z) > 0.9
    return phase(z)


def calibrate(ring):
    # At 7122 read one field difference and the phase difference of the
    # same charged visitor, one comparison after the separate launch.
    a, b = (0, 1), (2, 3)
    e = p.G * sp.Matrix([N.Q[t] for t in p.START])
    _, base = ring.shot(p.START, e, [])
    _, pulse = ring.shot(p.START, e, [a])
    _, test = ring.shot(p.START, e, [b])
    write = test[0] - e
    d = write[2]
    z = write.dot(pulse[1] - base[1])
    readings = [phase_record(ring, v, v + write, int(d)) for v in (pulse[1], base[1])]
    return dict(
        reader=[p.SITES[x] for x in b],
        launch=[p.SITES[x] for x in a],
        weighted=str(z),
        clocks=readings,
    )


def scale(cal, from_hits):
    x, y = cal["clocks"]
    return -(angle(x, from_hits) - angle(y, from_hits)) / (2 * R(cal["weighted"]))


def decode(clocks, length, cal, from_hits=False):
    def drop(bill):
        d = bill["write"]
        return -angle(bill, from_hits) / (2 * d * scale(cal, from_hits)) - R(
            d * length, 2
        )

    return drop(clocks[0]) - drop(clocks[1])


def compare(chart, cal, booked, loop=False):
    # Two separately commissioned preparations. Keep all ten loads.
    start = p.START.copy()
    blank = start.copy()
    for j in (0, 1, 5, 7):
        blank[j] = N.U
    steps = [(6, 7)] if booked else []
    if loop:
        # Transpose 7122 and 7041 back along the rest of the rim.
        steps += [(2, 3)] + transposition([2, 1, 0, 5, 4, 3])
    arms = []
    for stocks in (start, blank):
        e = p.G * sp.Matrix([N.Q[z] for z in stocks])
        labels, series = chart.shot(stocks, e, steps)
        assert p.C.dot(series[0]) == (24 if loop else 0)
        arms.append((labels, series[0]))
    paths = [path.copy() for path in PATHS]
    if not booked:
        paths[3].insert(0, 7)
    rows = []
    for path in paths:
        clocks = [clock(chart, word, e, path) for word, e in arms]
        value = decode(clocks, len(path) - 1, cal)
        assert abs(decode(clocks, len(path) - 1, cal, True) - float(value)) < 1e-11
        rows.append(
            dict(path=[p.SITES[k] for k in path], clocks=clocks, mixed=str(value))
        )
    inferred = sum(k * R(row["mixed"]) for k, row in zip(COEFF, rows, strict=True)) / 36
    # Score the result only now. No total energy or target field enters decode.
    g = arms[0][1] - arms[1][1]
    span = sum(
        (k * chart.vector(path) for k, path in zip(COEFF, paths, strict=True)),
        sp.zeros(10, 1),
    )
    assert chart.d * span == chart.d * g and chart.c.dot(g) == 0
    assert inferred == p.price(g)
    return dict(
        steps=[[p.SITES[x], p.SITES[y]] for x, y in steps],
        readings=rows,
        work=str(inferred),
    )


def reciprocal(chart, labels, taps, lam):
    """A parked exchange followed by a disjoint voltage reading, then roles reversed."""
    d = chart.d
    rhs = sp.Matrix([N.Q[z] for z in labels])
    e = d.T * (d * d.T + sp.ones(d.rows)).inv() * rhs
    _, idle = chart.shot(labels, e, [])
    records = []
    for a, b in (taps, taps[::-1]):
        x, y = a
        i, j = b
        w = N.Q[labels[y]] - N.Q[labels[x]]
        r = N.Q[labels[j]] - N.Q[labels[i]]
        after, frames = chart.shot(labels, e, [a])
        assert w * r and (after[i], after[j]) == (labels[i], labels[j])
        v = chart.vector(b)
        z = [r * v.dot(live - base) for live, base in zip(frames, idle, strict=True)]
        # One common visible eigenvalue in this cross response.
        c = 2 - R(lam, 9)
        J = (z[2] - c * z[1] + z[0]) / (2 - c)
        assert z[3] == c * z[2] - z[1] + (2 - c) * J
        records.append(
            dict(
                launch=[chart.sites[k] for k in a],
                receiver=[chart.sites[k] for k in b],
                writes=[w, r],
                weighted=list(map(str, z)),
                J=str(J),
                rate=str(-J / 54),
            )
        )
    assert records[0]["weighted"] == records[1]["weighted"]
    return records


def run(collider=None):
    ring, lead, source, word = setup()
    if collider:
        p.authenticate(collider)
        assert enclosure.support.archive(collider) == source
    cal = calibrate(ring)
    star = compare(ring, cal, True)
    before = compare(ring, cal, False)
    pulse = compare(ring, cal, True, True)

    def ix(t):
        return lead.sites.index(enclosure.BASE + t)

    pairs = [reciprocal(ring, p.START, [a, (2, 3)], 6) for a in ((0, 6), (0, 1))]
    pairs += [
        reciprocal(lead, word, [(ix(664), ix(y)), (ix(666), ix(689))], 7)
        for y in (688, 667)
    ]
    ring.check(collider)
    lead.check(collider)
    prices = []
    for a in (R(1, 36), -R(1, 12)):

        def charge(k):
            return R(N.N[k], 12) + a * N.Q[k]

        assert all(charge(k) >= 0 for k in range(7))
        for chart in (ring, lead):
            for trial, record in zip(chart.trials, chart.results, strict=True):
                assert sum(map(charge, trial["word"])) == sum(
                    map(charge, record["labels"])
                )
        prices.append(
            dict(
                coefficient=str(a),
                lower=str(charge(N.L)),
                all_ten=str(sum(map(charge, p.START))),
            )
        )
    return dict(
        release=p.l.RELEASE,
        run=p.l.RUN,
        manifest_sha256=p.l.MANIFEST,
        pair_sha256=sha256(p.OUT.read_bytes()).hexdigest(),
        lead_sha256=sha256(enclosure.support.OUT.read_bytes()).hexdigest(),
        initial=dict(
            sites=p.SITES,
            stocks=p.START,
            blank_upper=[p.SITES[i] for i in (0, 1, 5, 7)],
        ),
        coefficients=COEFF,
        calibration=cal,
        booked=star,
        before=before,
        common_turn=pulse,
        reciprocal=pairs,
        prices=prices,
        sharp_replays=len(ring.trials) + len(lead.trials),
        rest_energy=None,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("collider", nargs="?", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    body = json.dumps(run(args.collider), indent=2) + "\n"
    if args.write:
        OUT.write_text(body)
    assert OUT.read_text() == body
    print(
        "Checked mixed readings, two backgrounds, orientation and the material-price controls."
    )
