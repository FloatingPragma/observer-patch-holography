"""Two disjoint cut clocks at the receivers of a single shared face."""

import argparse
from cmath import exp, phase
from fractions import Fraction as Q
import json
from pathlib import Path
from struct import Struct

from ..contact.port import read as port
from ..contact import read as contact

HERE = Path(__file__).resolve().parent
pump = port.pump
BASE = pump.BASE
PR = pump.r.price
CUTS = ((1374, 1375, 1369, 1371), (1312, 1315, 1488))
EXTRA = (1238, 1368, 1372, 1313, 1616, 1324)
LOWER = (1366, 1327)


def sample():
    root = PR.send.m.ARCHIVE / PR.send.m.RUN / "material"

    def read(name, i):
        fmt = Struct(PR.stock.FORMATS[name])
        with (root / name).open("rb") as f:
            f.seek(i * fmt.size)
            return fmt.unpack(f.read(fmt.size))

    data = []
    for i in (275498, 275499, 275493, 275495, 275436, 275439, 275612):
        (key,) = read("keys.u64", i)
        peers = read("neighbors.u32", i)
        record = read("rows.u8", i)
        assert record[47] == 1
        data.append(
            [
                i,
                key,
                [
                    [j, read("keys.u64", j)[0], x >> 4]
                    for j, x in zip(peers, record[4:7], strict=True)
                ],
            ]
        )
    return data


def charts(full):
    src, p, C, A, _, _ = port.chart(full)
    db = json.loads((HERE / "neighbors.json").read_bytes())
    if full:
        assert sample() == db
    neigh = {v - BASE: {w - BASE for _, w, s in peers if s != 3} for _, v, peers in db}
    assert set(neigh) == set(sum(CUTS, ()))
    edges = [(t[0] - BASE, t[3] - BASE) for t in p["taps"]]
    for v, peers in neigh.items():
        assert peers == {j for e in edges if v in e for j in e if j != v}
    colors = {1360, 1361, 1362, *EXTRA}
    lowers = {1363, *LOWER}
    arm = contact.s.MATCHED[1]

    def stock(a):
        if a in colors or a + BASE in arm:
            return 1
        if a in lowers:
            return 5
        return 6 if a + BASE == pump.r.A else 0 if a + BASE == pump.r.B else 4

    stocks = {u: stock(u) for pair in edges for u in pair}
    assert (
        set(EXTRA + LOWER) <= set(stocks)
        and sum(pump.r.CHARGE_THIRDS[z] for z in stocks.values()) == 0
    )
    # Replay every supply circuit with the extra spectator charges.
    basis, _ = pump.circuits(
        p,
        C,
        set(
            json.loads((pump.ledger.HERE / "readings.json").read_bytes())["cut"][
                "owners"
            ]
        ),
    )
    for k, c in enumerate(src["circuits"]):
        for sign in (1, -1):
            state = stocks.copy()
            z = [0] * len(edges)
            for a, b in c["positive_exchanges"][::sign]:
                i, j = a - BASE, b - BASE
                t = pump.r.swap_term(state[i], state[j])
                state[i], state[j] = t.left, t.right
                direct = (i, j) in edges
                z[edges.index((i, j) if direct else (j, i))] += (
                    t.flux if direct else -t.flux
                )
            assert state == stocks and pump.Matrix(z) == sign * basis[:, k]
    endpoints = set()
    cuts = []
    for group in CUTS:
        assert all(stocks[i] == 4 for i in group)
        z = [int(i in group) - int(j in group) for i, j in edges]
        assert not any(C.T * pump.Matrix(z))
        taps = []
        for n, (i, j) in enumerate(edges):
            if z[n]:
                assert not endpoints.intersection({i, j})
                endpoints.update((i, j))
                assert pump.r.swap_term(stocks[i], stocks[j]).flux == z[n]
                assert min(p["left"][n], p["right"][n]) >= 0
                taps.append(n)
        assert group[0] in endpoints and len(taps) == len(group)
        cuts.append((taps, z))
    return src, p, C, stocks, cuts


def control(p, C, states, cuts):
    # Replace contact 33 by the other path on face 15.
    direct = pump.Matrix(cuts[0][1])
    changed = direct + C[:, 15]
    assert changed[33] == 0 and C[33, 15] == -1
    edges = [(t[0] - BASE, t[3] - BASE) for t in p["taps"]]
    x, y = edges[33]
    path = [x]
    while path[-1] != y:
        options = [
            j if i == path[-1] else i
            for k, (i, j) in enumerate(edges)
            if C[k, 15]
            and k != 33
            and path[-1] in (i, j)
            and (j if i == path[-1] else i) not in path
        ]
        assert len(options) == 1
        path.extend(options)
    pairs = list(zip(path, path[1:]))
    word = pairs + pairs[-2::-1]
    z = list(direct)
    z[33] = 0
    order = states.copy()
    for i, j in word:
        w = pump.r.swap_term(order[i], order[j])
        order[i], order[j] = w.left, w.right
        if (i, j) in edges:
            z[edges.index((i, j))] += w.flux
        else:
            z[edges.index((j, i))] -= w.flux
    order[x], order[y] = order[y], order[x]
    assert order == states and pump.Matrix(z) == changed
    m = [u.dot(C[:, 15]) for u in (direct, changed)]
    assert m == [0, 6]
    return dict(path=path, challenge=[str(-Q(x, 27)) for x in m])


def writer(p, C, stocks, f):
    # Independent internal marks must leave the charged encounter untouched.
    # In particular 1573 and 1594 no longer have guaranteed order.
    edges = [(t[0] - BASE, t[3] - BASE) for t in p["taps"]]
    rim = {
        a if C[k, f] > 0 else b: b if C[k, f] > 0 else a
        for k, (a, b) in enumerate(edges)
        if C[k, f]
    }
    assert len(rim) == 6 and not {1573, 1594}.intersection(rim)
    x = min(i for i, j in rim.items() if (stocks[i], stocks[j]) == (4, 1))
    walk = [x]
    for _ in range(6):
        walk.append(rim[walk[-1]])
    assert walk[-1] == x
    tour = list(zip(walk, walk[1:]))
    word = tour + tour[-2:0:-1]
    for sign in (1, -1):
        z = [0] * C.rows
        state = stocks.copy()
        for i, j in word[::sign]:
            t = pump.r.swap_term(state[i], state[j])
            state[i], state[j] = t.left, t.right
            forward = (i, j) in edges
            z[edges.index((i, j) if forward else (j, i))] += (
                t.flux if forward else -t.flux
            )
        assert state == stocks and pump.Matrix(z) == sign * C[:, f]
    return [list(e) for e in word]


def stamp(m, n, label):
    # In each bank choose uniformly among the 2^(m-1) parity settings.
    angle = -m * n / 108 + label
    z = exp(1j * angle)
    p = [round(0.5 + x / 2**m, 9) for x in (z.real, z.imag)]
    measured = phase(complex(*(x - 0.5 for x in p)))
    assert abs(measured - angle) < 2e-8
    return p, measured


def held(a, b):
    # Cancel both independent origins at the middle two marks.
    ratio = (b[2] - b[1]) / (a[2] - a[1])
    return ratio, [b[i] - b[1] - ratio * (a[i] - a[1]) for i in (0, 3)]


def run(full=False):
    src, p, C, states, cuts = charts(full)
    data = contact.run(full)
    assert data == json.loads((contact.HERE / "readings.json").read_bytes())
    # Add all compensation on the same exterior component.
    reach = {1362}
    while True:
        grown = reach | {
            u - BASE
            for t in p["taps"]
            if any(v - BASE in reach for v in t[:4:3])
            for u in t[:4:3]
        }
        if grown == reach:
            break
        reach = grown
    assert set(EXTRA + LOWER) <= reach and 1573 not in reach
    # The source contrast marker precedes three independent signed marks.
    output = [dict(count=3, first=data["ages"][0]["exterior_component"])]
    for t, f, s in ((6, 0, 1), (10, 3, 1), (17, 0, -1)):
        v = list(map(int, s * C[:, f]))
        y = port.slots(p, pump.step(p, v, [Q()] * C.cols)[0])
        assert y == (y[0], 0, -y[0]) * 2 and y[0] == Q(5 * s if f == 0 else 4, 171)
        output.append(
            dict(
                count=t + 1,
                first=str(y[0]),
                face=p["ids"][f],
                positive_word=writer(p, C, states, f),
            )
        )
    stamps = []
    for i, (taps, z) in enumerate(cuts):
        m = len(taps)
        assert sum(v * v for v in z) == m
        assert all(C[:, f].dot(pump.Matrix(z)) == 0 for f in (0, 3, 8, 15))
        banks = []
        for item in output:
            probs, phi = stamp(m, item["count"] - 2, (0.2, -0.17)[i])
            banks.append(dict(positive=probs, phase=round(phi, 10)))
        stamps.append(
            dict(
                observer=BASE + CUTS[i][0],
                cut=list(CUTS[i]),
                taps=taps,
                phase_rate=str(-Q(m, 108)),
                banks=banks,
            )
        )
    a, b = [[x["phase"] for x in h["banks"]] for h in stamps]
    ratio, err = held(a, b)
    assert abs(ratio - 0.75) < 1e-6 and max(map(abs, err)) < 1e-7
    slip = held(a, [*b[:3], b[-1] - 1 / 36])[1][-1]
    assert abs(slip + 1 / 36) < 1e-7
    return dict(
        release=src["release"],
        run=src["run"],
        manifest_sha256=src["manifest_sha256"],
        extra_colour=list(EXTRA),
        extra_lower=list(LOWER),
        marks=output,
        hands=stamps,
        ratio=round(ratio, 9),
        held_residuals=[round(e, 9) for e in err],
        late_stamp=round(slip, 9),
        route_control=control(p, C, states, cuts),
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
        print(
            "Verified both continuous hands, four registrations and the route challenge."
        )
    else:
        print(json.dumps(result, indent=2))
