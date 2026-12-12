"""Three equal charged encounters with a pilot and a confined oscillation."""

import argparse
from fractions import Fraction as Q
import json
from pathlib import Path
from mpmath import iv

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained.ledger.pump import (
    read as pump,
)
from .. import read as rates

HERE = Path(__file__).resolve().parent
s = rates.s
a = s.real
CONTACT = 7
PILOT = 8
OBSERVERS = (1374, 1312)
P = -Q(4, 171 * 54)
COMM = Q(10, 4617)


def advance(source):
    return [((x + y) / 3, y - 2 * x, w) for x, y, w in source]


def characteristic(source, i, j):
    return sum(a(w) * iv.cos(a((i * x + j * (x + y) / 3) / 54)) for x, y, w in source)


def bounds(value):
    # Record a conservative interval at the printed scale.
    return [
        round(x, 16) + (-1e-16 if i == 0 else 1e-16)
        for i, x in enumerate(s.bounds(value))
    ]


def predicted(source):
    # The common vacuum covariance has 3 < variance < 11,
    # 1/2 <= lag-one correlation <= 1 on every completion.
    var = iv.mpf([3, 11])
    corr = iv.mpf([1 / 2, 1])
    one = iv.exp(-var / 5832)
    plus = iv.exp(-2 * var * (1 + corr) / 5832)
    minus = iv.exp(-2 * var * (1 - corr) / 5832)
    first, same, greater, lower = [
        characteristic(source, i, j) for i, j in [(1, 0), (0, 1), (1, 1), (-1, 1)]
    ]
    # Second exchange probability contrast in the absence of a mark.
    change = one * (first - 1) / 8
    s0, c0 = iv.sin(iv.pi / 12), iv.cos(iv.pi / 12)
    u, v = s0 * c0**2, s0**3
    k = a(COMM)

    def current(x, y, z):
        imaginary = iv.sin(k / 2) * (
            u * u * plus * x - u * v * minus * y
        ) - u * v * one * z * iv.sin(k)
        return 2 * iv.sin(a(P)) * imaginary

    delta = current(greater - 1, lower - 1, same - 1)
    assert change < 0 and delta > 0
    return dict(
        fractions=[bounds(x) for x in (first, same, greater, lower)],
        exchange_change=bounds(change),
        blank_write=bounds(current(1, 1, 1)),
        occupied_write=bounds(current(greater, lower, same)),
        contrast_write=bounds(delta),
        exterior_component=bounds(delta / 171),
    ), delta


def receive(p, outward, reply, owner, amount):
    key = s.PREFIX + owner
    direct, back = [s.vectors(p, z, key) for z in (outward, reply)]
    assert sum(direct) == sum(back) == 0
    norm = sum(x * x for x in direct)
    dot = sum(x * y for x, y in zip(direct, back, strict=True)) / norm
    area = (direct[0] * back[1] - direct[1] * back[0]) / norm
    assert dot < 0 and area != 0
    return dict(
        owner=key,
        direct=list(map(str, direct)),
        back=list(map(str, back)),
        dot=str(dot),
        area=str(area),
        turn=bounds(iv.sqrt(3) * a(area) * amount),
        lag=bounds(2 * a(dot) * amount),
    )


def run(full=False):
    data = pump.run(full)
    assert data["manifest_sha256"] == s.R.PIN
    src = [(Q(m, 3) + n, -2 * Q(m), Q(w)) for m, n, w in pump.MIX]
    assert all(row["history"][-1]["field"] == "722" for row in data["paths"])
    p, C, A = pump.chart()
    assert p["ids"][PILOT] == 77347
    assert data["circuits"][4]["face"] == 77347 and not data["circuits"][4]["inside"]
    assert len(data["circuits"][4]["positive_exchanges"]) > 0
    M = s.MATCHED[1]
    assert p["taps"][CONTACT][:4:3] == [s.PREFIX + 1573, s.PREFIX + 1594]
    # Independent balanced potential at this clock, from the earlier chart.
    price = rates.r.r.price
    rows = json.loads((price.HERE / "sample.json").read_bytes())[1]
    ids, lo, hi, _ = price.chart(rows, 5)
    x = pump.Matrix([int(i in M) - 3 * int(i == s.A) for i in ids])
    assert lo * x == hi * x
    potential = dict(zip(ids, map(Q, lo * x), strict=True))
    assert potential[s.PREFIX + 1573] - potential[s.PREFIX + 1594] == Q(1, 2)
    assert s.swap_term(1, 4).flux == -1
    # The exterior source's extra static star is disjoint from both clock owners.
    assert s.PREFIX + 1573 in M and s.PREFIX + 1594 not in M
    assert all(s.PREFIX + k not in M for k in (1360, 1361, 1362, 1363))
    unit = [int(i == CONTACT) for i in range(C.rows)]
    signal = list(map(int, C[:, PILOT]))
    L = list(map(int, C[:, 0] - C[:, 1]))
    assert sum(x * y for x, y in zip(signal, L, strict=True)) == 0
    assert signal[CONTACT] == 0 and L[CONTACT] == -1
    K = (C[CONTACT, :] * A.inv() * C[CONTACT, :].T)[0]
    assert Q(K) == Q(20, 19) and Q(K) * 6 / 54**2 == COMM

    def step(u):
        return list(rates.late.trace(p, u, 2))[1]

    out, back = step(signal), step(unit)
    assert out[CONTACT] / 54 == P
    if full:
        s.bridge.paths.r.collider([dict(**p, arms=[signal, unit, L])])
    ages = []
    for age in (0, 1, 2):
        for x, y, w in src:
            assert (12 * x * x + 2 * y * y - 4 * x * y) / 36 == 722
        assert sum(w * x * x for x, y, w in src) == Q(6498, 5)
        result, amount = predicted(src)
        stations = []
        for i in OBSERVERS:
            for v in (signal, L, unit):
                assert s.vectors(p, v, s.PREFIX + i) == [0, 0, 0]
            stations.append(receive(p, out, back, i, amount))
        assert Q(stations[0]["area"]) * Q(stations[1]["area"]) < 0
        ages.append(dict(age=age, **result, stations=stations))
        src = advance(src)
    assert ages[0]["contrast_write"][0] > ages[1]["contrast_write"][1]
    return dict(
        release=data["release"],
        run=data["run"],
        manifest_sha256=data["manifest_sha256"],
        exposure="pi/6",
        pilot_phase=str(P),
        commutator=str(COMM),
        ages=ages,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--verify", action="store_true")
    opts = parser.parse_args()
    result = run(opts.full)
    if opts.verify:
        assert result == json.loads((HERE / "readings.json").read_bytes())
        print("Verified the three-encounter clock and both outgoing records.")
    else:
        print(json.dumps(result, indent=2))
