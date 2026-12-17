"""Certified order extension for fork 204. Standard library only. No archive writes."""

import json
from hashlib import sha256
from itertools import combinations
from math import comb, isqrt, sqrt
from pathlib import Path
from struct import unpack

HERE = Path(__file__).resolve().parent
H = HERE.parents[2]
ARCHIVE = H.parents[1] / "cloud/receipts/level202-r13952"
MANIFEST = "e19aabc637ba02465c032deec76563468ba489a48b94d65d6d530af503b7459a"
OLD = "aab521670b633c0851993095345e3dff55095e0c43461ceff577d13b4730a5be"
SITES = "1cd50eb7958cbed07ce2a23c147255b22dd42020e21bd3d6f2a5b288e03c1110"
UNIT = 10**9
NAMES = "DBACXZUTHYVL"
FORK = tuple(
    1600534000 + i for i in (782, 777, 730, 731, 728, 776, 729, 550, 556, 559, 545, 722)
)


def read(path, pin):
    payload = path.read_bytes()
    assert sha256(payload).hexdigest() == pin
    return json.loads(payload)


def decode(row, base):
    key, c, b, p, flags = unpack("<IHHBH", bytes.fromhex(row[7]))
    assert key == base + row[0] and p < 243
    a = [(p // 3**i) % 3 - 1 for i in range(5)]
    assert a == [1, 1, 1, 1, -1]
    assert [(flags >> (2 * i + 2)) & 3 for i in range(7)] == [0, 1, 0, 1, 0, 1, 0]
    return [c, *(c - x for x in a[:3]), b, b - a[3], b - a[4]]


def inputs():
    assert __debug__
    reg = read(ARCHIVE / "manifest.json", MANIFEST)
    assert reg["job"] == "20261216-v5-r13952-02"
    proof = read(H / "common/join/proof.json", OLD)
    source = read(H / "diamonds/certificate.json", proof["order_source"])
    central = read(H / "receivers/central.json", proof["central"])
    sites = read(HERE.parent / "returns/sites.json", SITES)
    assert (
        proof["manifest"]
        == sites["manifest"]
        == central["manifest_sha256"]
        == source["manifest_sha256"]
        == MANIFEST
    )
    assert sites["join"] == central["joined_sha256"] == source["joined_sha256"]
    order = proof["order"]
    assert (
        order["denominator"] == UNIT
        and order["cut"] == -10
        and order["parent_radius"] == 15000
    )
    assert order["margin_numerator"] == 9000 and order["horizon"] == 10**14
    keys = order["keys"] + list(FORK)
    panel = keys[:7]
    assert len(keys) == len(set(keys)) == 31 and panel == source["receivers"]
    logs = {k: read(ARCHIVE / "journals" / k, h) for k, h in source["journals"].items()}
    stopped = {
        row["receiver"]: row["productive_ticks"]
        for row in logs["histories.json"]["records"]
    }
    stops = [stopped[i] for i in panel]
    assert stops == source["stops"]
    d = {(x, y): n for y, x, n, *_ in logs["exchanges.json"]["rows"]}
    arrivals = {x["key"]: x["versions"] for x, _ in central["report"]}
    for x in panel:
        row = [d[x, y] if x != y else 0 for y in panel]
        assert arrivals.get(x, row) == row
        arrivals[x] = row
    remote = source["source_readings"][0]
    assert remote["key"] == keys[7]
    arrivals[keys[7]] = remote["versions"]
    base = sites["base"]
    by_id = {base + r[0]: r for r in sites["rows"]}
    assert len(by_id) == len(sites["rows"]) == 111
    rows = {k: by_id[x] for k, x in zip(NAMES, FORK, strict=True)}
    visits = {k: decode(row, base) for k, row in rows.items()}
    views = json.loads((HERE.parent / "scopes/views.json").read_bytes())["registration"]
    angular = json.loads((HERE / "receipt.json").read_bytes())
    assert views["manifest"] == angular["manifest"] == MANIFEST
    assert views["extract"] == angular["extract"] == SITES
    assert views["homes"] == list(FORK[:6]) and views["receivers"] == panel
    assert views["versions"] == list(visits.values())[:6]
    arrivals.update(zip(FORK, visits.values(), strict=True))

    def link(x, y):
        row = rows[x]
        i = row[2].index(rows[y][0])
        return unpack("<3H", bytes.fromhex(row[3])[8:14])[i], row[5][i]

    for edge, rank in (("CA", 31), ("CX", 19), ("CU", 3)):
        assert link(*edge) == link(*edge[::-1]) == (rank, 0)
    for x, y in combinations("AXU", 2):
        assert max(abs(a - b) for a, b in zip(visits[x], visits[y], strict=True)) == 2
    return order, stops, [arrivals[x] for x in keys]


def extend(order, times, height):
    rows = list(order["coordinates"])
    for name, t in zip(NAMES, times[19:], strict=True):
        a, b = t[0] - 3777, t[4] - 1023
        rows.append(
            [
                (326690 + 88 * a - 14 * b) * (UNIT // 100),
                (24720 + 162 * a + 205 * b) * (UNIT // 100),
                height * UNIT if name == "D" else 0,
                500 * UNIT,
            ]
        )
    return rows


def d2(a, b):
    return sum((x - y) ** 2 for x, y in zip(a[:3], b[:3], strict=True))


def check(rows, times, stops):
    assert len(rows) == len(times) == 31 and len(stops) == 7
    last = stops + [0] * 24
    pairs = sum(comb(k + 1, 2) for k in last)
    windows = 0
    for i, (x, t) in enumerate(zip(rows, times, strict=True)):
        assert len(t) == 7 and -9 * UNIT < x[3] and x[3] + last[i] * UNIT < 14000 * UNIT
        gap = (15000 - 10 - 1 - last[i]) * UNIT - x[3]
        assert gap > 0 and sum(a * a for a in x[:3]) < gap**2
        tol = 9000 if i < 19 else UNIT // 20
        for j, n in enumerate(t):
            if i == j:
                assert n == 0
                continue
            assert 0 < n <= last[j]
            y = rows[j]
            delta = n * UNIT + y[3] - x[3]
            if not (
                delta > tol
                and max(0, delta - UNIT + tol) ** 2 < d2(x, y) < (delta - tol) ** 2
            ):
                raise ValueError((i, j, n))
            windows += 1
            steps = min(last[i] + 1, last[j] + 1 - n)
            pairs += steps * (last[j] + 1 - n) - comb(steps, 2)
    for x, y in combinations(rows, 2):
        assert d2(x, y) > max(abs(x[3] - y[3]) + 9000, UNIT // 50) ** 2
    events = len(rows) + sum(stops)
    assert events == 86550 and windows == 210 and 2 * 14000**2 * UNIT < 9000 * 10**14
    return {
        "events": events,
        "windows": windows,
        "comparable": pairs,
        "incomparable": comb(events, 2) - pairs,
    }


def cells(rows, times):
    """One centre and 30 private separators per tag on the common cut."""
    occupied = {tuple(x[:3]) for x in rows}
    assert len(occupied) == 31
    err = 2000
    assert 14000**2 * UNIT < err * 10**14
    for i, x in enumerate(rows):
        radius = x[3] + 10 * UNIT
        for j, y in enumerate(rows):
            if i == j:
                continue
            last = times[i][j] - 1 if j < 7 else 0
            outer = y[3] + (10 + last) * UNIT
            denom = isqrt(d2(x, y) * UNIT**2)
            p = tuple(
                v + (v - w) * (radius - 4000) * UNIT // denom
                for v, w in zip(x[:3], y[:3], strict=True)
            )
            # Distinct cells at integer grid spacing three have disjoint unit balls.
            p = tuple(3 * (z // 3) for z in p)
            while any(
                tuple(p[k] + a[k] for k in range(3)) in occupied for a in OFFSETS
            ):
                p = (*p[:2], p[2] + 3)
            assert (
                d2(p, x) < (radius - err - 1) ** 2 and d2(p, y) > (outer + err + 1) ** 2
            )
            occupied.add(p)
    assert len(occupied) == 961
    return len(occupied)


OFFSETS = [
    (i, j, k)
    for i in range(-2, 3)
    for j in range(-2, 3)
    for k in range(-2, 3)
    if i * i + j * j + k * k <= 4
]


def run():
    order, stops, times = inputs()
    report = {}
    for h in [0, 20]:
        rows = extend(order, times, h)
        checked = check(rows, times, stops)
        assert checked["events"] == order["events"] + 12
        assert checked["comparable"] == order["comparable"] + sum(
            last + 1 - n for t in times[19:] for n, last in zip(t, stops, strict=True)
        )
        report[str(h)] = {
            **checked,
            "cells": cells(rows, times),
            "DB": sqrt(d2(rows[19], rows[20])) / UNIT,
        }
    return report


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
