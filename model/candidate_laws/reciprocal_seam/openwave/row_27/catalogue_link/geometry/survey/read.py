"""A reversible pilot and a neighbouring exchange clock on the work channel."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path
from math import inf, nextafter
from mpmath import iv
from sympy import Matrix, zeros

from model.candidate_laws.reciprocal_seam.electric import swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.budget import (
    one,
)
from ..echo import read as bridge

HERE = Path(__file__).resolve().parent
R = one.b.r
A = 1360241572
B = 1360241575
PREFIX = 1360240000
HALF = Q(1, 324)
PILOT = -Q(5, 171 * 54)
MATCHED = [
    tuple(PREFIX + x for x in cols)
    for cols in [(1569, 1573, 1580), (1573, 1241, 1234), (1242, 1569, 1573)]
]


def real(q):
    return iv.mpf(q.numerator) / int(q.denominator)


def bounds(x):
    return [nextafter(float(x.a), -inf), nextafter(float(x.b), inf)]


def launch(p, C, colours):
    # Transpose two neighbours along one arc, then transpose back on the other.
    ring = [0, 3, 5, 4, 1, 2]
    ids = {k for j in ring for k in p["taps"][j][:4:3]}
    stocks = {k: 1 if k in colours else 4 for k in ids}
    assert len(ids) == 6 and not ids.intersection({A, B, PREFIX + 1573, PREFIX + 1594})
    i = next(
        i
        for i, j in enumerate(ring)
        if len({stocks[z] for z in p["taps"][j][:4:3]}) == 2
    )
    order = ring[i:] + ring[:i]
    first = order + order[-2:0:-1]
    positive = first if stocks[p["taps"][order[0]][0]] == 4 else first[::-1]
    for sign in (1, -1):
        word = stocks.copy()
        flux = [0] * len(C)
        for j in positive[::sign]:
            a, b = p["taps"][j][:4:3]
            s = swap_term(word[a], word[b])
            word[a], word[b] = s.left, s.right
            flux[j] += s.flux
        assert word == stocks and flux == (sign * C[:, 0]).tolist()
    return positive


def vectors(p, field, owner):
    slots = {}
    for i, t in enumerate(p["taps"]):
        if owner in t[:4:3]:
            assert min(p["left"][i], p["right"][i]) >= 0
            sign = 1 if owner == t[0] else -1
            slots[t[1] if sign == 1 else t[4]] = sign * field[i]
    assert len(slots) == 3
    return [slots[k] for k in range(3)]


def panel(full):
    modes = bridge.run(full)
    assert modes == json.loads((bridge.HERE / "readings.json").read_bytes())
    p, _, _ = bridge.direction.prepare()
    C = bridge.paths.r.incidence(p)
    arms = [
        [3 * int(i == 6) for i in range(len(C))],
        C[:, 0].tolist(),
        [int(i == 7) for i in range(len(C))],
    ]
    if full:
        bridge.paths.r.collider([dict(**p, arms=arms)])
    source, pilot, relay = [bridge.step(p, v, [Q()] * len(p["ids"]))[0] for v in arms]
    assert all(z[7] == z[10] for z in (source, pilot))
    assert source[7] == -Q(1, 3) and pilot[7] == -Q(5, 171)
    assert not arms[1][7] and not arms[1][6]
    assert not arms[1][10] and not arms[0][7]
    assert p["taps"][7][:4:3] == [PREFIX + 1573, PREFIX + 1594]
    assert swap_term(1, 4).flux == -1
    assert relay[0] == -Q(1, 171)
    triples = []
    for owner in (A, B):
        assert not any(vectors(p, arms[1], owner)) and not any(
            vectors(p, arms[2], owner)
        )
        a, b = [vectors(p, t, owner) for t in (pilot, relay)]
        norm = sum(x * x for x in a)
        dot = sum(x * y for x, y in zip(a, b, strict=True)) / norm
        cross = (a[0] * b[1] - a[1] * b[0]) / norm
        assert sum(a) == sum(b) == 0 and dot == Q(149, 194)
        assert cross == (1 if owner == A else -1) * Q(95, 194)
        triples.append(
            dict(owner=owner, direct=list(map(str, a)), reply=list(map(str, b)))
        )
    return p, C, triples


def response(x, gamma):
    h = real(HALF)
    delta = real(PILOT)
    v = iv.exp(-iv.mpf([3, 11]) / 5832)
    s = sum(a * iv.exp(iv.mpc(0, real(b))) for a, b in zip(x, gamma, strict=True))
    j = iv.sin(delta) * iv.sin(h) * s / 2
    a = iv.mpc(real(Q(149, 194)), real(Q(95, 194)) * iv.sqrt(3))
    out = {}
    for key, value in (("cos", j.real), ("sin", j.imag)):
        if 0 in value:
            assert gamma[0] == -gamma[2] and gamma[1] == 0
            assert (key == "cos" and x[0] == -x[2]) or (key == "sin" and x[0] == x[2])
            out[key] = dict(write=[0, 0], echo=[0, 0], turn=[0, 0], lag=[0, 0])
        else:
            u = v * value
            out[key] = dict(
                write=bounds(u),
                echo=bounds(-u / 171),
                turn=bounds(a.imag * u),
                lag=bounds(2 * a.real * u),
            )
    return out


def run(full=False):
    old = (one.b.HERE / "one.json").read_bytes()
    data = one.run()
    assert json.loads(old) == data and data["manifest_sha256"] == R.PIN
    p, C, triples = panel(full)
    rows = json.loads((one.o.price.HERE / "sample.json").read_bytes())[1]
    ids, lo, hi, lap = one.o.price.chart(rows, 5)
    menus = {}
    for name, sets in (("original", one.o.price.COLOURS[1]), ("matched", MATCHED)):
        entries = []
        angles = []
        for cols in sets:
            assert PREFIX + 1573 in cols and PREFIX + 1594 not in cols
            charge = Matrix([int(k in cols) - 3 * int(k == A) for k in ids])
            u = lo * charge
            assert u == hi * charge
            zero = zeros(lap.rows - len(ids), 1)
            assert lap * u.col_join(zero) == charge.col_join(zero)
            w = dict(zip(ids, map(Q, u), strict=True))
            z = w[PREFIX + 1573] - w[PREFIX + 1594]
            assert z == w[PREFIX + 1594] - w[PREFIX + 1595]
            voltage = w[A] - w[B]
            angle = (2 * z - 1) / 108
            angles.append(angle)
            assert (
                5 * z == 1 - voltage
                and ((voltage + 3) ** 2 - voltage**2) / 72 == -Q(45, 2) * angle
            )
            path = launch(p, C, cols)
            entries.append(
                dict(
                    colours=list(cols),
                    positive=path,
                    z=str(z),
                    clock=str(angle),
                    return_contact=0,
                )
            )
        assert angles[1] == 0 and angles[0] > 0 > angles[2]
        if name == "original":
            assert angles[0] == -angles[2] / 2 == Q(7, 204 * 54)
            assert [str((2 * Q(k) - 1) / 108) for k in data["shifts"][::2]] == list(
                map(str, angles)
            )
        else:
            assert angles[0] == -angles[2] == Q(5, 204 * 54)
            assert all(
                sum(PREFIX + j in t["colours"] for j in (1234, 1569)) == 1
                for t in entries
            )
        directions = {}
        for key, x in dict(
            cross=(-1, 0, 1),
            reverse=(1, 0, -1),
            field_null=((1, -2, 1) if name == "matched" else (2, -3, 1)),
        ).items():
            work = -Q(45, 2) * sum(k * v for k, v in zip(x, angles, strict=True))
            assert (work == 0) == (key == "field_null")
            directions[key] = dict(
                weights=list(x), work=str(work), derivatives=response(x, angles)
            )
        menus[name] = dict(arms=entries, directions=directions)
    clocks = bridge.marker.flight.hands(
        [A, B] + [PREFIX + i for i in (1573, 1594, 1595, 1234, 1569)], 77458
    )
    return dict(
        release=bridge.paths.r.m.RELEASE,
        run=bridge.paths.r.m.RUN,
        manifest_sha256=R.PIN,
        work_sha256=sha256(old).hexdigest(),
        bridge_sha256=sha256((bridge.HERE / "readings.json").read_bytes()).hexdigest(),
        pilot=str(PILOT),
        receivers=triples,
        clocks=clocks,
        menus=menus,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--full", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Assertions required")
    data = run(args.full)
    if args.verify:
        assert data == json.loads((HERE / "readings.json").read_bytes())
        print("Verified the clock, both pilot signs and the two receiving triples.")
    else:
        print(json.dumps(data, allow_nan=False, indent=2))
