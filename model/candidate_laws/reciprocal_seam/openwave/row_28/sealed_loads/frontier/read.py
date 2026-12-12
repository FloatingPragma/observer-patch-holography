"""Future shared records conditional on a receiver's actual journal."""

import argparse
from collections import defaultdict
from fractions import Fraction as Q
import json
from pathlib import Path
import numpy as np
from model.cosmology import PLANCK_LENGTH, C, MPC
from ...late_query import collect
from ...late_query.read import N, P, logs, uncertainty

HERE = Path(__file__).resolve().parent
TRACE = HERE / "sides.json"
RADIUS = 3952
FIRST = 1100
WIDTH = 1800
DEPTH = 1100
LIMIT = 1024
K = 4400


# Sum of vertex triples inside the common level-186 triangle.
def point(k):
    s = (1, 1, 1)
    for _ in range(16):
        k, r = divmod(k, 4)
        a, b, c = s
        if r == 3:
            s = (a + c, a + b, b + c)
        else:
            t = (2 * a + b + c, b, c)
            s = t[-r:] + t[:-r]
    assert k == 0 and sum(s) == 3 * 2**16
    return s


def context():
    meta = collect.metadata()
    p = collect.RS / "runs" / meta["receipt"]
    assert collect.digest(p) == meta["files"][meta["receipt"]]["sha256"]
    ref = json.loads(p.read_bytes())
    start = int(ref["observer_native_address"]) - int(ref["key_offset_base"])
    assert start == 1597151118 and int(ref["key_offset_base"]) % 4**16 == 0
    assert ref["level"] == 202 and meta["last_exact_version"] == 2 * RADIUS
    center = point(start)
    assert all(c % 3 == 2 for c in center)
    assert min(center) > 3 * (RADIUS + DEPTH + 4)
    return meta, start, center


def sample(root):
    meta, start, center = context()
    assert collect.digest(root / collect.RUN / "manifest.json") == collect.MANIFEST
    journal = root / meta["journal"]
    assert collect.digest(journal) == meta["files"][meta["journal"]]["sha256"]
    rows = [["-"] * (RADIUS + 1) for _ in range(3)]
    last = seen = 0
    home = []
    for keys, versions, values in collect.packed_blocks(journal, meta["origin_count"]):
        assert versions.min() >= 0 and versions.max() <= 2 * RADIUS and keys[-1] < 4**16
        home.extend(keys[versions == 0].tolist())
        seen += len(keys)
        for i in np.flatnonzero(versions == 2 * RADIUS):
            last += 1
            coord = point(int(keys[i]))
            change = tuple(x - y for x, y in zip(center, coord, strict=True))
            if min(change) != -3 * RADIUS:
                continue
            k = change.index(-3 * RADIUS)
            j, rem = divmod(change[(k + 1) % 3], 3)
            assert not rem and 0 <= j <= RADIUS
            assert rows[k][j] == "-" and int(values[i]) in (0, 1, 2, 4, 5, 6, 8, 9, 10)
            rows[k][j] = format(int(values[i]), "x")
    assert seen == meta["origin_count"] and home == [start]
    return dict(
        receiver=start,
        through=2 * RADIUS,
        total=seen,
        last=last,
        center=list(center),
        release=meta["release"],
        manifest_sha256=collect.MANIFEST,
        journal_sha256=collect.digest(journal),
        sides=list(map("".join, rows)),
    )


steps = ((1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1))


def norm(x, y):
    return max(abs(x), abs(y), abs(x + y))


def polygons(k=11):
    path = {(0, 0), (1, 0)}
    a = [0] * (k + 1)

    def loop(x, y, area):
        m = len(path)
        for dx, dy in steps:
            j, h = x + dx, y + dy
            if j == h == 0:
                a[m] += abs(area)
            elif (j, h) not in path and norm(j, h) + m <= k:
                path.add((j, h))
                loop(j, h, area + x * h - y * j)
                path.remove((j, h))

    loop(1, 0, 0)
    return a


def walks(limit=22):
    out = [0]
    current = {(0, 0, None): 1}
    for _ in range(limit):
        later = defaultdict(int)
        for (x, y, back), count in current.items():
            for i, (dx, dy) in enumerate(steps):
                if i != back:
                    later[x + dx, y + dy, (i + 3) % 6] += count
        out.append(sum(n for (x, y, _), n in later.items() if x == y == 0))
        current = later
    return out


def proof(holes):
    assert N == 20 * 4**202
    p = 1 - Q(15, 16) ** 2
    x = 5 * p
    v = N // 2 + 2
    circ = Q(6 * v, 50 * N)
    strip = Q(6 * (DEPTH + 1), 5) * x**WIDTH / (1 - x) / p**holes
    long_cycle = N * circ * x ** (LIMIT + 1) / ((LIMIT + 1) * (1 - x))
    # A mixed circuit reaching the far exterior has a long exterior run.
    near = 10**9
    assert 10 * (RADIUS + DEPTH + 4) ** 2 < near
    excursion = near * 6 * x**LIMIT
    assert LIMIT + 4 < DEPTH
    # Regular vertices farther than 22 steps from any original edge.
    exceptional = 60 * (2**202 + 1) * 6**23
    regular = polygons()
    nb = walks()
    cover = Q(0)
    for k in range(3, 23):
        general = Q(35, 100) * k * k
        base = regular[k] * 6 if k <= 11 else nb[k] * general
        cover += (
            Q(v * base + exceptional * 6 * 5 ** (k - 2) * general, 2 * k * N) * p**k
        )
    cover += Q(35, 100) * circ * x**23 * (23 - 22 * x) / (1 - x) ** 2
    ceiling = Q("0.00299")
    assert cover < ceiling
    assert 2 * (ceiling - cover) ** 2 * N / (Q(3, 2) * 3_000_000**2) > 400
    cluster = v * (1 + p) ** (5 * K + 1) / 2**K
    size = near * (1 + 2 * K) + K
    diameter = 10 * size * (60 * (2**202 - 1) + 19)
    m = N * Q("0.997")
    assert N * (1 - ceiling) - 2 * near > m
    assert N + 1 < 2**410
    delta = Q(1, 10**5)
    assert 2 * m * delta**2 > 400
    fixed = Q("0.79628")
    rare = logs(Q(7, 5))[0] + (Q(2, 7) - delta) * logs(Q(5))[0]
    assert (rare - fixed) * m - (6 * diameter + 2) * 410 > 400
    error = Q("0.0975")
    deficit = fixed - P * N / m
    assert deficit > uncertainty(error)
    risk = strip + excursion + long_cycle + cluster + 3 * Q(10, 27) ** 400
    assert risk < Q(1, 10**100)
    # Counterfactual full journal in a single quarter-area budget.
    upper = 3 * Q("3.141593") / (fixed * m * Q(PLANCK_LENGTH) ** 2)
    assert upper < Q("5.5e-53")
    assert upper * (Q(C) * Q(MPC) / 1000) ** 2 < 3 * Q("39.61") ** 2
    assert fixed * m / N - P > Q("0.38614")
    assert deficit - uncertainty(error) > Q("0.00017")
    return dict(
        strip_failure=float(strip),
        if_complete_journal_lambda_upper="5.5e-53",
        if_complete_journal_rate_upper="39.61",
        long_excursion=float(excursion),
        long_cycle=float(long_cycle),
        cluster=float(cluster),
        areas=regular,
        closed_walks=nb,
        expected_fraction=float(cover),
        total_failure_upper="1e-100",
        exterior_fraction_lower="0.997",
        diameter_upper=str(diameter),
        log_alternatives_per_owner_lower=float(fixed * m / N),
        proposed_per_owner=float(P),
        query_error_over=float(error),
        entropy_margin=float(deficit - uncertainty(error)),
    )


def record():
    r = json.loads(TRACE.read_text())
    meta, start, c = context()
    assert (r["center"], r["receiver"], r["total"]) == (
        list(c),
        start,
        meta["origin_count"],
    )
    assert r["journal_sha256"] == meta["files"][meta["journal"]]["sha256"]
    assert r["manifest_sha256"] == collect.MANIFEST and r["release"] == meta["release"]
    assert r["through"] == 2 * RADIUS
    a = r["sides"]
    assert len(a) == 3 and all(len(s) == RADIUS + 1 for s in a)
    holes = a[0][FIRST : FIRST + WIDTH].count("-")
    return dict(
        source_sha256=collect.digest(TRACE),
        last_count=r["last"],
        sides=[len(s) - s.count("-") for s in a],
        first=FIRST,
        width=WIDTH,
        depth=DEPTH,
        holes=holes,
        **proof(holes),
    )


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--mounted", type=Path)
    opt = ap.parse_args()
    if opt.mounted:
        assert sample(opt.mounted) == json.loads(TRACE.read_text())
    print(json.dumps(record(), indent=2))
