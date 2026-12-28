"""Reconstruct field polarity, open flight, task price and causal-order controls."""

import argparse
from collections import Counter, deque
import gzip
from itertools import product
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
read_books = runpy.run_path(
    str(HERE.parents[4] / "collective_current/signed_source/two_turns/read.py")
)["read_books"]
L, R = 33358346, 33358363
INJECT = (33358437, 33358366)
EXIT = (33358351, 33358356)
M, TASK = 33358435, 33358438
LEADS = (
    (33358351, 33358344, 33358433, 33358438, M),
    (33358356, 33358451, 33358460, 33358463, 33358456, M),
)
MODES = ("LtoR", "RtoL", "zero", "shamL", "shamR")


def money(tickets):
    paid = Counter()
    for (u, v, _), n in tickets.items():
        paid[u, v] += n
    return paid


def track(local, src, tickets):
    todo = {
        u: deque(v for k, v, _ in entries if k == "out") for u, entries in local.items()
    }
    path = [src]
    while todo.get(path[-1]):
        path.append(todo[path[-1]].popleft())
    assert len(path) == sum(tickets.values()) + 1
    return path


def verify():
    d = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    rows = {(r["priority"], r["mode"], r["src"], r["tag"]): r for r in d["rows"]}
    assert len(d["rows"]) == len(rows) == 40 and set(rows) == set(
        product((0, 1), MODES, INJECT, (0, 1))
    )
    scores = []
    examples = []
    delayed = 0
    meter_books = {}
    for (p, mode, src, tag), r in rows.items():
        incident = INJECT.index(src)
        gate = (L, R)[incident]
        other = (R, L)[incident]
        roster = d["rosters"][p]
        prep, ticks = read_books(r["prepare"], roster)
        fundamental = money(ticks)
        expected = {"LtoR": {(L, R): 1}, "RtoL": {(R, L): 1}}.get(mode, {})
        assert fundamental == expected
        grants = {"LtoR": [L, L], "RtoL": [R, R]}.get(mode, [L, R])
        retained = Counter(grants)
        for (u, v), n in fundamental.items():
            retained[u] -= n
            retained[v] += n
        assert retained == {L: 1, R: 1}
        release, tickets = read_books(r["release"], roster)
        side = {"LtoR": 0, "RtoL": 1, "shamL": 0, "shamR": 1}.get(mode, incident)
        path = track(release, src, tickets)
        mid = [gate]
        if mode == "zero":
            mid += [other, gate]
        elif side != incident:
            mid.append(other)
        assert path == [src, *mid, *LEADS[side]]
        assert all(t == tag for u, v, t in tickets)
        work, w = read_books(r["task"], roster)
        assert release[M] == [("in", LEADS[side][-2], tag)] and work[M][0] == (
            "out",
            TASK,
            tag,
        )
        assert ("in", M, tag) in work[TASK]
        blank1, _ = read_books(r["blank"][0], roster)
        blank2, _ = read_books(r["blank"][1], roster)
        assert not blank1 and blank2[M][0] == ("out", TASK, 0)
        sourcefirst, first = read_books(r["delayed"][0], roster)
        later, second = read_books(r["delayed"][1], roster)
        assert first == {(src, gate, tag): 1} and M not in sourcefirst
        assert fundamental + money(tickets) == money(first) + money(second)
        assert later[M] == release[M] and r["lateTask"][str(M)] == r["task"][str(M)]
        if mode in ("LtoR", "RtoL"):
            assert len(prep[gate]) == 1 and prep[gate][0][1] == other
            assert release[gate][0] == sourcefirst[gate][0] == ("in", src, tag)
            assert release[gate][0] != prep[gate][0]
        if mode.startswith("sham"):
            reference = rows[p, "LtoR" if mode == "shamL" else "RtoL", src, tag]
            assert (
                r["release"] == reference["release"] and r["task"] == reference["task"]
            )
        if p == 0 and tag == 0:
            examples.append(
                dict(
                    mode=mode,
                    source=src,
                    fieldTicket=[list(e) for e in fundamental],
                    path=path,
                    meterReceipt=dict(entry=1, credit=1, payer=LEADS[side][-2]),
                    meterIssue=dict(entry=2, credit=1, payee=TASK),
                    delayedFirstLeg=[src, gate],
                    earlyFirstAtGate=prep.get(gate, release[gate])[0],
                    lateFirstAtGate=sourcefirst[gate][0],
                )
            )
        if mode in ("LtoR", "RtoL", "zero"):
            scores.append((p, mode, incident, tag, side))
            meter_books[p, mode, incident, tag] = (
                r["release"][str(M)] + r["task"][str(M)]
            )
        if tag:
            ordinary = rows[p, mode, src, 0]
            for field in ("prepare", "release", "task"):
                projection = {
                    k: bytes(w % 8 for w in bytes.fromhex(v)).hex()
                    for k, v in r[field].items()
                }
                assert projection == ordinary[field]
        delayed += 1
    for p, i, t in product((0, 1), repeat=3):
        destinations = dict(
            (m, side) for a, m, b, c, side in scores if (a, b, c) == (p, i, t)
        )
        assert destinations == dict(LtoR=0, RtoL=1, zero=i)
    for p, t in product((0, 1), repeat=2):
        for mode in ("LtoR", "RtoL", "zero"):
            assert (meter_books[p, mode, 0, t] == meter_books[p, mode, 1, t]) == (
                mode != "zero"
            )
    return dict(
        exposures=len(rows),
        activeReversals=16,
        shams=16,
        zero=8,
        delayedControls=delayed,
        examples=examples,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    d = verify()
    raw = json.dumps(d, indent=2) + "\n"
    target = HERE / "readings.json"
    if args.record:
        target.write_text(raw)
    assert target.read_text() == raw
    print("40 matched-work exposures and their 40 delayed controls verified.")
