"""Compare actual issues, receiver doors and two local mark streams."""

from bisect import bisect_left
from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LAB = run_path(str(HERE.parent / "read.py"))
load, books = LAB["load"], LAB["opt"]["books"]


def bounds(pair):
    da, db = pair
    return F(db - 1, da + 1), F(db + 1, da - 1)


def interval(x, y):
    return (y[0] - x[0], y[1] - x[1])


def score(row, chart, near, e, v, motors, step, phase, enabled):
    event, tickets, _ = books(row["prior"], row["words"], chart)
    de, dv = motors
    streams = {e: [], v: []}
    turns = phase + 39 * step + 12
    for motor, site in zip(motors, (e, v), strict=True):
        paid = [z for u, z in tickets.items() if u[0] == motor]
        assert len(paid) == 3 * turns
        for dest in chart[str(motor)]["doors"]:
            assert sum(z[0] == dest for z in paid) == turns
        streams[site] = sorted(z for z in paid if z[0] == site)
    for cuts in row["prices"]:
        for attempts, site in zip(
            cuts,
            (25, next(int(h) for h in chart if int(h) % 10**6 == 788037)),
            strict=True,
        ):
            assert len(attempts) == 2 and not attempts[0]
            _, one, _ = books({s: "" for s in attempts[-1]}, attempts[-1], chart)
            ((issued, received),) = one.items()
            assert issued[0] == site and received[0] in chart[str(site)]["doors"]
    paid = defaultdict(list)
    for u, z in sorted(tickets.items(), reverse=True):
        if u[0] not in motors:
            paid[u[0]].append((u, z))
    marks = streams[e]
    assert [(e, j) for j in row["admissions"]] == [
        marks[phase + n * step - 1] for n in range(40)
    ]
    if not enabled:
        assert not row["captures"] and not paid
        return {}, []
    heard = {}
    paths = []
    assert len(row["captures"]) == 40
    for n, (j, stop) in enumerate(
        zip(row["admissions"], row["captures"], strict=True), 1
    ):
        p = e
        prior = (e, j)
        path = [e]
        while p not in near:
            idx, z = paid[p].pop()
            assert idx[0] == prior[0] and idx[1] > prior[1]
            if len(path) == 1:
                sent = idx
            prior = z
            p = z[0]
            path.append(p)
        assert z == tuple(stop)
        paths.append(path)
        tx = bisect_left(marks, sent)
        assert tx == phase + (n - 1) * step
        if p == v:
            sender = path[-2]
            assert chart[str(v)]["incoming"].index(sender) == 2
            assert event[z] // 8 & 8
            heard[n] = (tx, bisect_left(streams[v], z))
    assert not any(paid.values())
    assert list(heard) == [2, 17, 28, 39]
    return heard, paths


def audit(panel, reference):
    chart, ring = panel["roster"], panel["ring"]
    rig = panel["trials"]["ring"]
    assert panel["trials"]["bypass"] == {}
    near = set(rig["near"])
    e, v, motors = rig["emitter"], rig["receiver"], rig["motors"]
    assert (
        e == ring[2]
        and v % 10**6 == 788056
        and motors[0] == 12
        and motors[1] % 10**6 == 788045
    )
    prefix = dict(rig["prior"])
    route, _ = LAB["follow"](ring[0], rig["drive"], prefix, chart)
    assert route == ring
    assert reference["trials"]["ring"]["drive"] == rig["drive"]
    ref = reference["trials"]["ring"]
    held = {}
    for state in ("drive", "quiet"):
        before = dict(ref["initial"])
        if state == "drive":
            LAB["follow"](ring[0], ref["drive"], before, chart)
        held[state] = [
            LAB["follow"](payer, text, before, chart)[0]
            for payer, stop, text in ref["cases"]["near/single/" + state]
        ]
    observed = {}
    for k, row in rig["rows"].items():
        state, d, p, on = k.split("/")
        step, phase, enabled = int(d), int(p), int(on)
        heard, paths = score(row, chart, near, e, v, motors, step, phase, enabled)
        if enabled:
            assert paths[:18] == held[state]
            observed[state, step, phase] = (heard, paths)
    for step in (12, 16):
        quiet, qp = observed["quiet", step, 3]
        drive, dp = observed["drive", step, 3]
        assert [
            (i + 1, len(q) - 1, len(d) - 1)
            for i, (q, d) in enumerate(zip(qp, dp, strict=True))
            if q != d
        ] == [(1, 7, 1), (2, 5, 3)]
        for state, (hits, paths) in (("drive", (drive, dp)), ("quiet", (quiet, qp))):
            later, p = observed[state, step, 7]
            assert paths == p and all(
                later[i] == (tx + 4, rx + 4) for i, (tx, rx) in hits.items()
            )
            pairs = [
                interval(hits[i], hits[j]) for i, j in ((2, 17), (17, 28), (28, 39))
            ]
            assert pairs == [
                (15 * step, 15 * step + int(state == "drive")),
                (11 * step, 11 * step - 1),
                (11 * step, 11 * step + 3),
            ]
            n = 28 if state == "drive" else 17
            assert paths[1] == paths[n - 1]
            assert interval(hits[2], hits[n]) == ((n - 2) * step, (n - 2) * step)
            ranges = [
                bounds(interval(hits[i], hits[j])) for i, j in combinations(hits, 2)
            ]
            assert max(lo for lo, hi in ranges) > min(hi for lo, hi in ranges)
            print(
                state,
                "cadence",
                step,
                "E/V spans",
                pairs,
                "same-route release pair",
                2,
                n,
                "exact mark totals",
                interval(hits[2], hits[n]),
            )
    return observed


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    actual = load(HERE / "books.json.gz")
    earlier = load(HERE.parent / "books.json.gz")
    assert (
        set(actual) == {"14", "18"} and actual["14"]["trials"] == actual["18"]["trials"]
    )
    assert audit(actual["14"], earlier["14"]) == audit(actual["18"], earlier["18"])
    print("Both collars, launch phases, cadences and dark controls verified.")
