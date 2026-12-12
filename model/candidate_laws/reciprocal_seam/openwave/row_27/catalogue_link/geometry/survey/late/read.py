"""Compare two disjoint exchange clocks after an arbitrary free flight."""

import argparse
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

from model.candidate_laws.reciprocal_seam.openwave.row_26.catalogue_source.stress.total.retained import (
    read as r,
)
from .. import read as s

HERE = Path(__file__).resolve().parent
PAIR = (0, 7)


def trace(p, u, steps=3):
    f = [Q()] * len(p["ids"])
    e = list(map(Q, u))
    for _ in range(steps):
        yield e
        e, f = s.bridge.step(p, e, f)


def check_loop(p, C, cols):
    # Reverse the negative 77458 loop, even after either opening order.
    ring = [7, 10, 11, 9, 6, 8]
    path = (ring + ring[-2:0:-1])[::-1]
    for a, b in [(6, 0), (4, 5), (5, 4)]:
        stock = {i: 1 if i in cols else 4 for j in ring for i in p["taps"][j][:4:3]}
        stock.update({s.A: a, s.B: b})
        start = stock.copy()
        e = [0] * len(C)
        for j in path:
            x, y = p["taps"][j][:4:3]
            t = s.swap_term(stock[x], stock[y])
            stock[x], stock[y] = t.left, t.right
            e[j] += t.flux
        assert start == stock and e == C[:, 1].tolist()
    return [s.launch(p, C, cols), path]


def run(full=False):
    raw = (r.HERE / "readings.json").read_bytes()
    src = r.run(full)
    assert json.loads(raw) == src and src["manifest_sha256"] == s.R.PIN
    p, _, _ = s.bridge.direction.prepare()
    C = s.bridge.paths.r.incidence(p)
    assert p["ids"][:4] == [77348, 77458, 77339, 77352]
    assert list(C[:6, 0]) == list(C[6:12, 1]) == [1] * 6
    assert p["corners"][:4] == [6, 6, 114, 6]
    assert all(y >= 0 for x, y in zip(p["left"], p["right"], strict=True) if x < 4)
    contacts = [p["taps"][i][:4:3] for i in PAIR]
    ids = sum(contacts, [])
    assert len(set(ids + [s.A, s.B])) == 6
    g, d = r.gradients()
    gg, dd = [[v[tuple(t)] for t in contacts] for v in (g, d)]
    assert gg == [Q(29, 102), -Q(5, 102)] and dd == [Q(5, 204), -Q(29, 204)]
    work = [x * y / 12 for x, y in zip(gg, dd, strict=True)]
    assert work == [Q(145, 249696)] * 2
    assert s.MATCHED == list(map(tuple, r.r.MATCHED))
    impulse = {i: [int(i == j) for j in range(len(C))] for i in (*PAIR, 6)}
    compact = (C[:, 0] - C[:, 1]).tolist()

    def K(v):
        return [9 * (a - b) for a, b in zip(*trace(p, v, 2), strict=True)]

    assert K([a - b for a, b in zip(impulse[0], impulse[7], strict=True)]) == compact
    assert K(compact) == [6 * x for x in compact] and compact[6] == -1
    tickets = [
        sum(Q(3 * r.FACE[f] * int(row[p["ids"].index(f)]), 408) for f in r.FACE)
        for row in C
    ]
    if full:
        s.bridge.paths.r.collider([dict(**p, arms=list(impulse.values()) + [compact])])
    T = {i: list(trace(p, e)) for i, e in impulse.items()}
    reference = list(trace(p, tickets))
    ages = []
    for n, u in enumerate([Q(1), Q(1, 3), -Q(5, 9)]):
        direct, cross = T[0][n][0], T[0][n][7]
        assert (direct, cross) == (T[7][n][7], T[7][n][0])
        assert direct - cross == 1 + (u - 1) / 6
        free = [Q(3, 2) * T[6][n][i] for i in PAIR]
        retained = [free[k] - reference[n][i] for k, i in enumerate(PAIR)]
        assert retained == [Q(3, 2) * v for v in dd]
        assert free[0] - free[1] == (1 - u) / 4
        ages.append(
            dict(
                n=n,
                mode=str(u),
                direct=str(direct),
                cross=str(cross),
                free=list(map(str, free)),
                retained=list(map(str, retained)),
            )
        )
    # Use the opposite-loop clock as an independent frequency reference.
    pilot = list(trace(p, compact, 2))
    gains = [sum(e[i] for e in pilot) / pilot[0][i] for i in PAIR]
    assert gains == [Q(4, 3)] * 2
    coefficient = gains[0]

    def stationary(k):
        z = [Q(a[k][0]) - Q(a[k][1]) for a in ages]
        return (z[2] - coefficient * z[1] + z[0]) / (2 - coefficient)

    assert stationary("free") == stationary("retained") == Q(1, 4)
    assert -5 * gg[1] == g[s.A, s.B]
    recovered = -Q(5, 3) * gg[1] * stationary("free")
    assert recovered == Q(src["stationary_work"]) == Q(25, 1224)
    setups = []
    for cols in s.MATCHED:
        signs = [
            s.swap_term(*(1 if i in cols else 4 for i in t)).flux for t in contacts
        ]
        assert signs[1] == -1 and abs(signs[0]) == 1
        remote = [
            -Q(signs[0] * signs[1], 54) * sum(Q(a["cross"]) for a in ages[:m])
            for m in (1, 2, 3)
        ]
        setups.append(
            dict(
                colours=list(cols),
                writes=signs,
                unit_loops=check_loop(p, C, cols),
                local=[str(-Q(a, 54)) for a in signs],
                remote=list(map(str, remote)),
            )
        )
    return dict(
        release=src["release"],
        run=src["run"],
        manifest_sha256=src["manifest_sha256"],
        source_sha256=sha256(raw).hexdigest(),
        contacts=contacts,
        recovered_field_work=str(recovered),
        opposite_loop_ratio=str(coefficient),
        differential_stationary=str(stationary("free")),
        hands=s.bridge.marker.flight.hands(ids, 77458),
        voltage=list(map(str, gg)),
        work=list(map(str, work)),
        ages=ages,
        setups=setups,
    )


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verify", action="store_true")
    parser.add_argument("--full", action="store_true")
    opts = parser.parse_args()
    data = run(opts.full)
    if opts.verify:
        assert data == json.loads((HERE / "readings.json").read_bytes())
        print(
            "Verified the two clocks, their reciprocal transfer and the differential source signal."
        )
    else:
        print(json.dumps(data, indent=2))
