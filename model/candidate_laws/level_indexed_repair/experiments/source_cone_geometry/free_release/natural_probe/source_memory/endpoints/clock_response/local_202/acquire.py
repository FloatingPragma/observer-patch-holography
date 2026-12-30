"""Acquire local meters and bilateral flux on the ordinary Level 202 opening."""

from collections import deque
from math import lcm
from pathlib import Path
from runpy import run_path
import sys

from flint import fmpz_mat

HERE = Path(__file__).resolve().parent
A = run_path(str(HERE.parent / "acquire.py"))
N, LAB = A["N"], A["LAB"]


def region(op):
    depth = {0: 0}
    queue = deque(depth)
    while queue:
        h = queue.popleft()
        if depth[h] == 6:
            continue
        for j in op.near[h]:
            v = int(j)
            assert v != op.sink
            if v not in depth:
                depth[v] = depth[h] + 1
                queue.append(v)
    return depth


def columns(sites, chart, meters):
    idx = {h: i for i, h in enumerate(sites)}
    mat = fmpz_mat(len(sites), len(sites))
    rhs = fmpz_mat(len(sites), len(meters))
    for h, i in idx.items():
        mat[i, i] = 3
        for v in chart[h][0]:
            if v in idx:
                mat[i, idx[v]] -= 1
    for j, y in enumerate(meters):
        rhs[idx[y], j] = 3
    solved = mat.solve(rhs)
    out = {}
    for j, y in enumerate(meters):
        col = [solved[i, j] for i in range(len(sites))]
        scale = lcm(*(int(x.denominator) for x in col))
        out[y] = [scale, [int(x * scale) for x in col]]
    return out


def acquire():
    op = N["prepare"](202)
    assert len(op.names) == 3226
    base = N["Settlement"](op).advance()
    depth = region(op)
    chart = {h: [base.near[h].tolist(), base.priority[h].tolist()] for h in depth}
    meters = [0, *sorted(chart[0][0])]
    inner = {r: sorted(h for h, k in depth.items() if k <= r) for r in (3, 5)}

    def survey(bank):
        out = []
        for lane in (0, 1):
            pay = {h: 3 for h in inner[5] if h % 2 == lane}
            branch = N["reserve"](bank, pay)
            N["advance_reserved"](branch, pay, limit=0)
            while all(branch.debit[h] == bank.debit[h] for h in pay):
                branch.advance(limit=1)
            out.append(A["fresh"](bank, branch, depth))
        return out

    emit = min(h for h in depth if depth[h] == 2)
    other = max(h for h in depth if depth[h] == 3)
    outer = min(h for h in depth if depth[h] == 6)
    pre = max(h for h in depth if depth[h] == 6)
    calibrations = {r: columns(roster, chart, meters) for r, roster in inner.items()}
    results = []
    for start in [base, A["release"](base, pre, 13)]:
        before = survey(start)
        cases = []
        for buyer, dose in ((emit, 17), (other, 41), (outer, 41), (outer, 0)):
            end = A["release"](start, buyer, dose)
            assert all(start.stock[h] == end.stock[h] == 1 for h in depth)
            words = A["fresh"](start, end, depth)
            pages = {h: bytes.fromhex(words.get(str(h), "")) for h in depth}
            edges = {}
            for r, roster in inner.items():
                records = []
                for h in roster:
                    for v in chart[h][0]:
                        if depth[v] <= r:
                            continue

                        def lane(u, port):
                            return bytes(b for b in pages[u] if b % 8 == port).hex()

                        into = [
                            lane(v, chart[v][0].index(h)),
                            lane(h, 3 + chart[h][1].index(v)),
                        ]
                        away = [
                            lane(h, chart[h][0].index(v)),
                            lane(v, 3 + chart[v][1].index(h)),
                        ]
                        records.append([v, h, into, away])
                edges[r] = records
            cases.append(
                dict(
                    after=survey(end),
                    edges=edges,
                    meters={y: pages[y].hex() for y in meters},
                    truth=[buyer, dose],
                )
            )
        results.append(dict(before=before, cases=cases))
    return dict(
        chart=chart,
        addresses={h: op.address(h) for h in depth},
        meters=meters,
        columns=calibrations,
        results=results,
    )


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:] not in ([], ["--record"]):
        raise SystemExit("Enable assertions.")
    LAB["archive"](HERE / "books.json.gz", acquire(), bool(sys.argv[1:]))
