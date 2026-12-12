"""Time the pressure readings with bridge orders on the same assembly."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from math import atan2, sin, cos
from pathlib import Path
from .. import read as strain
from ... import read as pump

HERE = Path(__file__).resolve().parent
r = pump.r
B = r.BASE
ARM = (1242, 1573, 1592)
LEAF = (1242, 1243)
GATE = (1592, 1544)
PRELOAD = ((1572, 1592, 1544, 1547), (1573, 1575, 1572, 1592, 1544, 1220))


def word(path):
    steps = list(zip(path, path[1:]))
    return steps + steps[-2::-1]


def marks(p, d, base, owners):
    db = json.loads((r.price.HERE / "sample.json").read_bytes())[1]
    ids = {i: k - B for i, k, *_ in db}
    nbr = {
        k - B: {
            ids[j] for j, t in zip(peers, states, strict=True) if t != 3 and j in ids
        }
        for _, k, peers, _, states, _ in db
    }
    assert nbr[1242] == {1243}
    assert {(a, b) for a in owners for b in nbr[a] - owners} == {GATE}
    idx, lo, hi, _ = r.price.chart(db, 5)
    q = pump.Matrix([int(i - B in ARM) - 3 * int(i == r.A) for i in idx])
    assert lo * q == hi * q
    v = dict(zip([k - B for k in idx], map(Q, lo * q), strict=True))
    edges = [(t[0] - B, t[3] - B) for t in p["taps"]]
    assert (
        sum(x * (v.get(i, 0) - v.get(j, 0)) for x, (i, j) in zip(d, edges, strict=True))
        == 0
    )
    stock = {
        k: (
            6
            if k == 1572
            else 0
            if k == 1575
            else 1
            if k in ARM or k in (1360, 1361, 1362)
            else 5
            if k == 1363
            else 4
        )
        for k in set(nbr) | {k for pair in edges for k in pair}
    }
    start = stock.copy()

    def drive(sequence):
        local = {}
        for i, j in sequence:
            swapped = r.swap_term(stock[i], stock[j])
            stock[i], stock[j] = swapped.left, swapped.right
            local[i, j] = local.get((i, j), 0) + swapped.flux
            local[j, i] = -local[i, j]
        return local

    for row in base["circuits"]:
        z = drive([(a - B, b - B) for a, b in row["positive_exchanges"]])
        col = p["ids"].index(row["face"])
        for j, (i, k) in enumerate(edges):
            u = int(p["left"][j] == col) - int(p["right"][j] == col)
            if col == 2 and i in owners:
                u = 0
            assert z.get((i, k), 0) == u
        assert stock == start and not z.get(GATE, 0) and not z.get(LEAF, 0)
    records = []
    for n in (0, 1, 2):
        sequence = sum((word(path) for path in PRELOAD[:n]), [])
        assert all(i in nbr[k] and k in nbr[i] for i, k in sequence)
        z = drive(sequence)
        projection = sum(x * z.get(e, 0) for x, e in zip(d, edges, strict=True))
        assert bool(projection) == (n == 1)
        gaps = []
        for a, b in (LEAF, GATE):
            assert (stock[a], stock[b]) == (1, 4)
            u = v[a] - v[b] + z.get((a, b), 0)
            w = r.swap_term(stock[a], stock[b]).flux
            assert w == -1
            gaps.append((u + w) ** 2 - u**2)
        assert gaps == [[-1, 1], [-1, -5], [-1, -3]][n]
        records.append(
            dict(
                exchanges=[list(e) for e in sequence],
                overlap=str(projection),
                gaps=list(map(str, gaps)),
            )
        )
        reverse = drive(sequence[::-1])
        assert stock == start and all(z[e] == -reverse[e] for e in z)
    return records


def hands(payments, g, slope):
    # A constant linear phase on the bridge and a fixed analyser zero
    # are unknown to the two-count inverse. The sign is early minus late.
    banks = []
    phases = []
    for i, gaps in enumerate(payments):
        angles = []
        counts = []
        for n in (1, 2):
            t = 0.17 - 0.13 * i + n * (slope - g * float(gaps[1]))
            x, y = (round((1 + w) / 2, 10) for w in (cos(t), sin(t)))
            angles.append(atan2(2 * y - 1, 2 * x - 1))
            counts.append([x, y])
        banks.append(counts)
        phases.append(angles[1] - angles[0])
    inferred = (phases[1] - phases[0]) / 4
    assert abs(inferred - g) < 2e-10
    return banks, inferred


def run(full=False):
    path = pump.HERE / "readings.json"
    raw = path.read_bytes()
    data = json.loads(raw)
    if full:
        assert pump.run(True) == data
    p, C, A = pump.chart()
    owners = {
        a - B
        for a in json.loads((pump.ledger.HERE / "readings.json").read_bytes())["cut"][
            "owners"
        ]
    }
    _, d = pump.drives(C, A)
    trials = marks(p, d, data, owners)
    gaps = [trials[i]["gaps"] for i in (0, 2)]
    assert pump.r.CHARGE_THIRDS[1] - pump.r.CHARGE_THIRDS[4] == 1
    banks, reading = hands(gaps, 1 / 108, 0.0)
    detuned, other = hands(gaps, 1 / 108, 0.04)
    assert abs(other - reading) < 4e-10
    assert (Q(gaps[0][1]) - Q(gaps[1][1])) / 108 == Q(1, 27)
    receipts = {}
    for name in ("original", "uniform_magnetic", "opposite_faces", "balanced", "outer"):
        results = []
        for s in (-strain.DELTA, strain.DELTA):
            x, ratio, _ = strain.score(p, C, A, d, name, s)
            results.append([str(x[0]), str(x[1]), str(ratio)])
        pressure = (
            Q(3249, 5) * (Q(results[1][2]) - Q(results[0][2])) / (2 * strain.DELTA)
        )
        receipts[name] = dict(samples=results, relative_price=str(pressure))
    assert receipts["uniform_magnetic"]["relative_price"] == "-2166/5"
    return dict(
        release=data["release"],
        run=data["run"],
        manifest_sha256=data["manifest_sha256"],
        transfer_sha256=sha256(raw).hexdigest(),
        colors=list(ARM),
        trials=trials,
        blank_zero=banks,
        linear_offset=detuned,
        measured=[round(reading, 11), round(other, 11)],
        controls=receipts,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--full", action="store_true")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    result = run(args.full)
    if args.verify:
        assert result == json.loads((HERE / "readings.json").read_bytes())
        print(
            "Verified the two bridge orders, offset challenge and clamped field ratios."
        )
    else:
        print(json.dumps(result, indent=2))
