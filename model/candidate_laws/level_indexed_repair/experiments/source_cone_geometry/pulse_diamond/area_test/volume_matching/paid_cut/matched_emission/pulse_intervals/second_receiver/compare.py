"""Ask 66 to announce its local reading of the first science tag."""

import argparse
from collections import deque
import ctypes
from dataclasses import replace
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from joint import CUT, after_source, book, incidence, load  # noqa: E402

TARGET = (43, 2, 657)
NO, YES = 4, 8
CASES = ((0, 1), (2, 0))
EXCLUDED = {0, 1, 3, 4, 9, 26, 66, 144, 434, 564}


def acquire(src, archived):
    import numpy as np

    sys.path.insert(0, str(HERE.parents[1]))
    from measure import (
        FIELDS,
        Settlement,
        View,
        advance_reserved,
        paid_words,
        prepare,
        reserve,
        ticket_meter,
    )

    init = prepare(202, seed=1501, stock=4, reverse_priority=True)
    cold = Settlement(replace(init, mask=np.zeros_like(init.mask))).advance()
    lib = ticket_meter()
    lib.select_ticket(1, 688)
    lib.select_train(2, 0)
    lib.second_train(-1, 0, 0)
    starts = [26] * 11 + [144] * 10
    data = {}
    for a, b in CASES:
        label = f"{a},{b}"
        donors = [0] * a + [3] * b + [9, 4, 1]
        clear = reserve(cold, donors)
        advance_reserved(clear, donors)
        assert clear.settled and (clear.stock[clear.a.active] == 1).all()
        assert (cold.stock[cold.a.active] == 1).all()
        assert paid_words(cold, clear) == archived[label + "/clearing"]
        data[label + "/source"] = {
            str(h): list(
                clear.funding_log.get((h, int(cold.credit[h] + cold.debit[h])), ())
            )
            for h in (0, 3)
        }
        for mode in ("on", "mute"):
            bank = reserve(clear, starts)
            advance_reserved(bank, starts, limit=0)
            view = View(*(getattr(bank, k).ctypes.data for k in FIELDS))

            def advance(n):
                assert (
                    lib.advance(
                        ctypes.byref(view),
                        bank.a.sink,
                        bank.a.bea,
                        bank.front.shape[1],
                        0,
                        n,
                    )
                    == 0
                )

            while len(bank.words(66)) < 3924 and not bank.settled:
                advance(1)
            local = bank.words(66)
            assert len(local) >= 3924
            word = int(local[3923])
            assert word & 7 == 3 + src["sites"]["66"]["priority"].index(43)
            assert sum((w & 7) >= 3 for w in map(int, local[:3924])) == 1961
            assert all(w & 7 >= 3 for w in local[3924:])
            code = YES if word >> 3 & 1 else NO
            if mode == "on":
                bank.mask[66] |= code
            advance(-1)
            assert bank.settled
            data[label + "/" + mode] = paid_words(clear, bank)
    return data


def date(r):
    return [*r[:3], list(r[4])]


def check(data, src, archived):
    cold = {int(h): row for h, row in src["sites"].items()}
    found = {}
    assert set(data) == {
        f"{a},{b}/{stage}" for a, b in CASES for stage in ("source", "on", "mute")
    }
    for h in ("434", "564"):
        for stage in ("clearing", "joint"):
            assert archived["0,1/" + stage].get(h) == archived["2,0/" + stage].get(h)
    for a, b in CASES:
        label = f"{a},{b}"
        clearing = book(archived[label + "/clearing"])
        state = after_source(cold, clearing)
        incidence(cold, clearing)
        sources = {}
        for h, expected in ((0, a), (3, b)):
            c, s = cold[h], state[h]
            got, issued = s["credit"] - c["credit"], s["debit"] - c["debit"]
            deposits = data[label + "/source"][str(h)]
            assert issued - got == sum(deposits) == expected
            sources[h] = dict(
                start=[c["debit"] + c["credit"], c["credit"]],
                end=[s["debit"] + s["credit"], s["credit"]],
                issues=issued,
                receipts=got,
                localDeposits=deposits,
            )
        found[label + "/source"] = sources
        old = book(archived[label + "/joint"])
        for mode in ("on", "mute"):
            words = book(data[label + "/" + mode])
            assert words.keys() == old.keys()
            for h, row in old.items():
                # Retain the two door-1 bits of the earlier five-mark instrument.
                assert bytes((w & 7) | ((w >> 3) & 24) for w in row) == bytes(
                    w & 31 for w in words[h]
                )
            rec, _, _, sent, got, edges, _ = incidence(state, words)
            origin = got[TARGET]
            test = rec[origin]
            assert test[:3] == (66, 3924, 1961) and test[3] >= 3
            old_clock = state[66]["credit"] + state[66]["debit"]
            full_reading = old[66][3924 - old_clock - 1] >> 3
            assert full_reading == (11 if (a, b) == (0, 1) else 1)
            code = YES if test[5] & 1 else NO
            assert code == (YES if (a, b) == (0, 1) else NO)
            seen = {}
            for i, (h, _, _, op, _, bits) in enumerate(rec):
                v = seen.get(h, 0)
                if op < 3:
                    assert bits & (YES | NO) == v
                else:
                    v |= bits & (YES | NO)
                    if i == origin and mode == "on":
                        v |= code
                    seen[h] = v
            hears = {}
            for i, r in enumerate(rec):
                if r[3] >= 3 and r[5] & (YES | NO):
                    assert r[5] & (YES | NO) == code
                    hears.setdefault(r[0], i)
            direct = [
                i
                for t, i in sent.items()
                if t[0] == 66
                and t in got
                and rec[got[t]][0] not in EXCLUDED
                and rec[i][5] & code
            ]
            assert bool(direct) == bool(hears) == (mode == "on")
            first = min(direct, key=lambda i: rec[i][1]) if direct else None
            destination = hears.get(564)
            path = []
            possible = {origin}
            pending = [origin]
            while pending:
                node = pending.pop()
                for nxt in edges[0][node]:
                    if nxt not in possible:
                        possible.add(nxt)
                        pending.append(nxt)
            reachable = {rec[i][0] for i in possible} - {66}
            if mode == "on":
                assert reachable == hears.keys() - {66}
            if destination is not None:
                queue = deque([origin])
                predecessor = {origin: None}
                while destination not in predecessor:
                    node = queue.popleft()
                    for nxt in edges[0][node]:
                        if nxt not in predecessor:
                            predecessor[nxt] = node
                            queue.append(nxt)
                n = destination
                while predecessor[n] is not None:
                    i = predecessor[n]
                    if rec[i][0] != rec[n][0]:
                        assert rec[i][4] == rec[n][4] and rec[n][5] & code
                        path.append([date(rec[i]), date(rec[n])])
                    n = i
                path.reverse()
            found[label + "/" + mode] = dict(
                at66=date(test),
                originalFiveMarkPayload=full_reading,
                hasFirstScience=bool(test[5] & 1),
                at564=date(rec[destination]) if destination is not None else None,
                causalPathTo564=564 in reachable,
                paidPathTo564=path,
                firstDirect=[date(rec[first]), date(rec[got[rec[first][4]]])]
                if first is not None
                else None,
                listeners=len(hears),
                eligibleListeners=len(hears.keys() - EXCLUDED),
            )
    return found


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--native", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("enable assertions")
    src = load(CUT / "nested_sources/books-202-1501.json.gz")
    prior = load(HERE.parent / "funding.json.gz")
    path = HERE / "books.json.gz"
    data = acquire(src, prior) if args.record or args.native else load(path)
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    result = json.dumps(check(data, src, prior), sort_keys=True, indent=2) + "\n"
    out = HERE / "readings.json"
    if args.record:
        path.write_bytes(gzip.compress(raw, mtime=0))
        out.write_text(result)
    assert gzip.decompress(path.read_bytes()) == raw and out.read_text() == result
