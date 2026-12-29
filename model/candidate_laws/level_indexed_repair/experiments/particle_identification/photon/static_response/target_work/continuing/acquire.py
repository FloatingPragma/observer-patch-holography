"""Operate one funded chamber, adding collectors without resetting any observer."""

from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path
import runpy
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
BASE = runpy.run_path(str(HERE.parent / "acquire.py"))
LAB, S = BASE["LAB"], BASE["S"]
SERVICE = LAB["RING_LAB"]["ring_lab"]["lab"]


def programs():
    base = [2, 3, 3, 3, 3, 3]
    menu = []
    for i in range(6):
        grants = base.copy()
        if i:
            grants[i] += 3
            grants[(i - 1) % 6] -= 1
            grants[(i + 1) % 6] -= 1
        menu.append(((), [s for s, n in enumerate(grants) for _ in range(n)]))
    return menu + [((0,), [3] * 18), ((0, 1), [4] * 55), ((0, 1, 5), [3] * 7)]


def acquire(width, *, with_probes=False):
    mesh, ids, _ = LAB["apparatus"](width)
    original = json.loads(
        gzip.decompress((HERE.parents[1] / "books.json.gz").read_bytes())
    )
    sites = original["sites"][:14]
    local = {ids[u]: u for u in ids}
    index = [ids[u] for u in sites]
    stock = np.zeros_like(mesh.stock)
    stock[index] = 1
    hand = np.zeros_like(mesh.hand)
    hand[index[:12]] = original["initial"]
    cold = S.Settlement(replace(mesh, stock=stock, hand=hand)).advance()
    bank = S.reserve(
        cold, Counter(index[s] for _, source in programs() for s in source)
    )
    roster = {}

    def chart(j):
        u = local[j]
        near = list(S.chart(u))
        payers = [local[v] for v in mesh.priority[j] if v >= 0]
        assert set(payers) == {v for v in near if not S.drain(v // 2)}
        roster[u] = [near, payers]
        return near

    def pay(b, payer):
        old = SERVICE["counts"](b)
        status = SERVICE["mounted"](b, [payer])
        entries = SERVICE["delta"](b, old)
        if status == 8:
            assert entries == {}
            return status
        assert status == 0
        u = local[payer]
        door = int(b.words(payer)[-1])
        assert door < 3
        v = chart(payer)[door]
        j = ids[v]
        assert b.near[payer, door] == j
        chart(j)
        slot = int(b.words(j)[-1])
        assert entries == {str(u): f"{door:02x}", str(v): f"{slot:02x}"}
        assert roster[v][1][slot - 3] == u and 3 <= slot < 6
        return [
            u,
            door,
            int(b.sent[payer, door]),
            int(b.credit[payer]),
            v,
            slot,
            int(b.credit[j]),
        ]

    def price(b, j):
        chart(j)
        cp = S.reserve(b, {})
        report = []
        while True:
            result = pay(cp, j)
            report.append(result)
            if result == 8:
                return report

    def prices():
        return {local[j]: price(bank, j) for j in index}

    def shoot(b, active, src):
        S.advance_reserved(b, [index[src]], limit=0)
        row = []
        while ready := [i for i in active if b.stock[index[i]] > 1]:
            (j,) = ready
            ticket = pay(b, index[j])
            assert ticket != 8
            row.append(ticket)
        return row

    probes = []

    def probe(active):
        readings = {}
        for src in range(1, 6):
            for inputs in ((src,), (3, src), (src, 3)):
                key = "".join(map(str, inputs))
                if key in readings:
                    continue
                fork = S.reserve(bank, [index[i] for i in inputs])
                flights = [shoot(fork, active, i) for i in inputs]
                readings[key] = [flights, price(fork, index[0])]
        return dict(dark=price(bank, index[0]), trials=readings)

    reports = [prices()]
    stages = []
    for held, sources in programs():
        active = [i for i in range(7) if i not in held]
        shots = []
        for s in sources:
            if held == (0,) and with_probes:
                probes.append(probe(active))
            shots.append(shoot(bank, active, s))
        if held == (0,) and with_probes:
            probes.append(probe(active))
        stages.append({"held": held, "sources": sources, "shots": shots})
        reports.append(prices())
    assert not bank.remaining
    if with_probes:
        return probes
    return dict(
        sites=sites,
        initial=[int(hand[j]) for j in index],
        roster=roster,
        stages=stages,
        reports=reports,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions. --record creates a missing archive.")
    for with_probes, name in ((False, "books.json.gz"), (True, "probes.json.gz")):
        result = acquire(4, with_probes=with_probes)
        assert result == acquire(6, with_probes=with_probes)
        buf = json.dumps(result, sort_keys=True, separators=(",", ":")).encode()
        archive = HERE / name
        if sys.argv[1:] and not archive.exists():
            with archive.open("xb") as f:
                f.write(gzip.compress(buf, mtime=0))
        assert gzip.decompress(archive.read_bytes()) == buf
    print(
        "One continuing bank, 9 stages, 10 work panels and all 19 probe cuts match on two collars."
    )
