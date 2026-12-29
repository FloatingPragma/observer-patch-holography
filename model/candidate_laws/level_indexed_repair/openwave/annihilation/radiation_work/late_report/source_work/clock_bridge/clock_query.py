"""Deliver observer 47's recorded credit to 0 after testing work at 13."""

import argparse
from array import array
from collections import Counter
from dataclasses import replace
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
WORK = run_path(str(HERE / "read.py"))
FREE, READER = WORK["FREE"], WORK["READER"]
ROUTE = (4, 1, 2, 9, 18, 7)
# Number of natural steps permitted from 47, independent extra unit at 13,
# and whether 13 gets one task permission.
ARMS = {
    "natural": (2, 0, True),
    "local": (0, 1, True),
    "held-at-26": (1, 1, True),
    "both": (2, 1, True),
    "no-task": (0, 0, False),
}
PACK = HERE / "queries.json.gz"


def acquire():
    _, flights, path, _, _ = WORK["source"]()
    lab = run_path(str(FREE / "acquire.py"))
    mounted = run_path(str(WORK["LAW"] / "openwave/charge_profile/nested/acquire.py"))[
        "mounted"
    ]
    opening = replace(
        lab["prepare"](202, seed=1503, stock=4, reverse_priority=True), bea=47
    )
    cold = lab["Settlement"](opening).advance()
    base = lab["settle"](cold, lab["grants"](11, lab["PAIRS"], "location"))
    assert (
        lab["since"](base, lab["checkpoint"](cold))
        == (lab["source_archive"](1503)["modes"]["location"]["runs"]["11"]["words"])
    )
    bank = lab["reserve"](base, {47: 36})
    for flight in flights[:35]:
        start = lab["checkpoint"](bank)
        lab["advance_reserved"](bank, [47])
        assert lab["since"](bank, start) == flight
    start = lab["checkpoint"](bank)
    lab["advance_reserved"](bank, [47], limit=0)
    lab["pay"](bank, array("i", path[:2106]))
    assert int(bank.credit[47]) == 1908 and int(bank.credit[0]) == 1933

    def pay(b, roster):
        start = lab["checkpoint"](b)
        lab["pay"](b, array("i", roster))
        return lab["since"](b, start)

    records = {}
    for name, (through, local, issue) in ARMS.items():
        funds = {u: 3 for u in ROUTE}
        if local:
            funds[13] = 1
        b = lab["reserve"](bank, funds)
        lab["advance_reserved"](b, funds, limit=0)
        crossing = pay(b, (47, 26)[:through])
        # Can 13 pay more than once? Give it three attempts on a separate copy,
        # then register an independently funded closing receipt from 24.
        meter = lab["reserve"](b, {24: 3})
        lab["advance_reserved"](meter, {24: 3}, limit=0)
        mark = lab["checkpoint"](meter)
        for _ in range(3):
            if mounted(meter, 13) not in (0, 8):
                raise RuntimeError("Work assay failed")
        budget = lab["since"](meter, mark)
        close = pay(meter, [24] * 3)
        assert (
            b.words(4).tobytes().hex()
            == READER["load"](HERE / "books.json.gz")["prefixAt4"]
        )
        task = pay(b, [13] if issue else [])
        relays = [pay(b, [h] * 3) for h in ROUTE]
        assert int(b.credit[0]) == 1934
        records[name] = dict(
            crossing=crossing,
            budget=budget,
            close=close,
            task=task,
            relays=relays,
            receivedAt0=[1934, int(b.front[0, 1933])],
        )
    lab["pay"](bank, array("i", path[2106:-1]))
    assert lab["since"](bank, start) == flights[35]
    return records


def verify():
    records = READER["load"](PACK)
    assert set(records) == set(ARMS)
    sites, flights, _, _, _ = WORK["source"]()
    reader = READER["Reader"](sites)
    # A mark from before the start of enrollment lies below 47's initial
    # credit. Every mark used in the decision is newer and travels on paid legs.
    initial = sites[47]["credit"]
    carry = Counter({47: initial})
    ticks = Counter({h: s["credit"] for h, s in sites.items()})

    def receive(marks, clock, u, v):
        clock[v] += 1
        marks[v] = max(marks[v], marks[u])
        if v == 47:
            marks[v] = clock[v]

    for index, flight in enumerate(flights[:36], 1):
        _, legs = reader.read(flight, 47)
        for _, sent, got in legs[:2106] if index == 36 else legs:
            if got:
                receive(carry, ticks, sent[0], got[0])
                assert ticks[got[0]] == got[2]
    assert ticks[0] == 1933 and carry[47] == ticks[47] == 1908
    assert carry[0] == carry[7] == 1907 and carry[4] == 1905

    def replay(raw, roster, marks, clock):
        words = {int(h): bytes.fromhex(s) for h, s in raw.items()}
        pos = Counter()
        transfers = []
        for u in roster:
            word = words[u][pos[u]]
            assert word % 8 < 3
            v = sites[u]["near"][word % 8]
            opposite = words[v][pos[v]]
            assert opposite % 8 == 3 + sites[v]["priority"].index(u)
            assert word // 8 == opposite // 8
            pos[u] += 1
            pos[v] += 1
            receive(marks, clock, u, v)
            transfers.append((u, v))
        assert all(pos[h] == len(w) for h, w in words.items())
        return transfers

    for name, (through, local, issue) in ARMS.items():
        row = records[name]
        marks, clock = carry.copy(), ticks.copy()
        crossed = replay(row["crossing"], (47, 26)[:through], marks, clock)
        assert crossed == [(47, 26), (26, 13)][:through]
        allowed = (through == 2) + local
        m, c = marks.copy(), clock.copy()
        replay(row["budget"], [13] * allowed, m, c)
        ends = replay(row["close"], [24] * 3, m, c)
        assert ends.count((24, 13)) == 1
        paid = replay(row["task"], [13] if issue else [], marks, clock)
        assert paid == ([(13, 4)] if issue else [])
        assert clock[4] == 1953 + issue
        assert marks[4] == (1908 if through == 2 else 1905)
        for u, next_site, raw in zip(
            ROUTE, (*ROUTE[1:], 0), row["relays"], strict=True
        ):
            legs = replay(raw, [u] * 3, marks, clock)
            assert (u, next_site) in legs and len(set(legs)) == 3
        expected = 1908 if name in ("natural", "both") else 1907
        assert marks[7] == expected
        assert row["receivedAt0"] == [clock[0], marks[0]] == [1934, expected]
        assert expected > initial
    assert {records[n]["task"]["4"] for n in ARMS if n != "no-task"} == {"fc"}
    # Even the full work-word suffix during the paid readout is identical at
    # the six relays and observer 0, across all five arms.
    assert all(r["relays"] == records["natural"]["relays"] for r in records.values())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--acquire", action="store_true")
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__ or (args.record and not args.acquire):
        parser.error("Enable assertions; --record requires --acquire")
    if args.acquire:
        data = acquire()
        if args.record:
            with PACK.open("xb") as stream:
                stream.write(
                    gzip.compress(
                        json.dumps(
                            data, sort_keys=True, separators=(",", ":")
                        ).encode(),
                        mtime=0,
                    )
                )
        assert data == READER["load"](PACK)
    verify()
    print(
        "Five physically delivered clock readings matched the paid paths and work standards."
    )
