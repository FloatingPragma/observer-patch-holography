"""Passive reader registrations and the extra comparison a purchase cut supplies."""

from collections import Counter
from dataclasses import replace
from itertools import permutations
import gzip
from hashlib import sha256
import json
from pathlib import Path
from runpy import run_path
import sys

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE / "passive.py"))
B = run_path(str(HERE / "acquire.py"))["BANK"]
LAB = B["BASE"]["LAB"]
panel = P["B"]["Q"]["census"]()[0]
sites = panel["sites"]
assert sites == [0, 7, 33, 65]


def run(launch, base, record, reverse):
    opening = LAB["Settlement"](base).advance(reverse=reverse)
    assert opening.settled and not opening.debit.any()
    bank = LAB["reserve"](opening, Counter(launch))
    mark = None
    for u in launch:
        before = int(bank.debit[33])
        LAB["advance_reserved"](bank, [u], reverse=reverse)
        assert bank.settled
        if before < 8 <= int(bank.debit[33]):
            assert u == 33 and int(bank.debit[33]) == 8 and int(bank.credit[33]) == 2
            # This snapshot is available to the laboratory only.
            mark = [int(bank.credit[i]) for i in sites] + [int(bank.stock[base.sink])]
    assert mark and not bank.remaining and bank.stock[base.sink] == record["collector"]
    assert record["books"] == [bank.words(h).tobytes().hex() for h in sites]
    assert record["funding"] == sorted(
        [u, t, *v] for (u, t), v in bank.funding_log.items()
    )
    log = [list(bank.journal(h)) for h in sites]
    assert log[2][10]["kind"] == "debit" and log[2][10]["peer"] is None
    assert log[2][10]["contact"][1:] == [1, 3]
    if base.bea == 33:
        assert [
            event["latestForeignCredit"]
            for event in log[2]
            if event["kind"] == "credit"
        ][:3] == [1, 4, 7]
        assert [e["latestForeignCredit"] for e in log[0] if e["kind"] == "credit"][
            :7
        ] == [0, 1, 1, 1, 1, 1, 2]
        assert log[2][11]["contact"] == log[0][13]["contact"]
        assert log[2][8]["contact"] == log[0][8]["contact"]
    return mark, log, bank.report()


def balanced(programs):
    _, move, routes, _, last = P["B"]["Q"]["census"]()
    positions = P["plans"]()[1][1:]
    for order in permutations(range(3)):
        p = programs[0].copy()
        for i, j in enumerate(order):
            k = positions[i]
            p[k : k + 5] = P["ORDERS"][j]
        counts, _, _ = P["F"]["analyze"](p, move, routes, last)
        assert len(counts) == 216 and set(counts.values()) == {4}
        yield p


def possible_cuts(record):
    # Only the projections of one realizing schedule are retained.
    rows = list(P["B"]["W"]["G"]["routes"](panel, record))
    uses = []
    queues = [[] for h in sites]
    doors = [[0] for h in sites]
    clock = [0]
    issued = Counter()
    for k, (path, end, _) in enumerate(rows):
        issued.update(path)
        uses.append({sites.index(h) for h in path})
        for i in uses[-1]:
            queues[i].append(k)
            doors[i].append((doors[i][-1] + path.count(sites[i])) % 3)
        if 0 in path:
            clock.append(clock[-1] + path.count(0) - (path[0] == 0))
        if end == (33, 1) and issued[33] == 8:
            marked = k
    # Keep warm-up fixed. Do not fix any science cut.
    live = {tuple(sum(k < len(B["F"]["WARM"]) for k in q) for q in queues)}
    out = {4: set(), 5: set(), 6: set()}
    while live:
        following = set()
        for pos in live:
            heads = [
                q[n] if n < len(q) else None for n, q in zip(pos, queues, strict=True)
            ]
            for k in set(heads) - {None}:
                if not all(heads[i] == k for i in uses[k]):
                    continue
                after = tuple(n + (i in uses[k]) for i, n in enumerate(pos))
                if k == marked:
                    out[clock[after[0]]].add(
                        "".join(str(q[n]) for q, n in zip(doors, after, strict=True))
                    )
                else:
                    following.add(after)
        live = following
    assert out == {
        4: {"1020", "1120", "1220"},
        5: {"2120", "2220"},
        6: {"0120", "0122", "0220", "0222"},
    }
    print(
        "All nine closing settings are feasible with the same books and fixed warm-up."
    )


def check():
    raw = gzip.decompress(P["DOC"].read_bytes())
    assert (
        sha256(raw).hexdigest()
        == "972e6280713524626f639c0895302a44719c30d241df168f6ac5ce5394822161"
    )
    records = json.loads(raw)
    programs = P["plans"]()[0]
    assert len(programs) == len(records) == 8
    P["measure"](panel, records[0], programs[0])
    possible_cuts(records[0])
    programs += list(balanced(programs))[1:]
    records += [records[0]] * 5
    orig = B["BASE"]["make_opening"](2026, True, panel)
    hands = orig.a.hand.copy()
    hands[sites] = [0] * 4
    for peer in sites[1:]:
        base = replace(orig.a, hand=hands, bea=peer)
        earlier = None
        for reverse in (False, True):
            cuts = []
            for order, record in zip(programs, records, strict=True):
                mark, log, report = run(
                    [*B["F"]["WARM"], *order], base, record, reverse
                )
                cuts.append(mark)
                if earlier is None:
                    earlier = log, report
                assert (log, report) == earlier
            assert cuts[:3] == [[4, 1, 2, 1, 12], [5, 2, 2, 1, 14], [6, 2, 2, 2, 16]]
            assert Counter(tuple(m) for m in [cuts[0], *cuts[8:]]) == Counter(
                {tuple(m): 2 for m in cuts[:3]}
            )
        assert (
            report["payments"] == 1956
            and report["absorbed"] == 870
            and report["reachedAda200"]
        )
    print(
        "78 runs. All four journals and final native reports agree for each registration."
    )
    print("Each snapshot 4, 5 or 6 on 0's clock occurs in two balanced circuits.")


if __name__ == "__main__":
    if not __debug__ or sys.argv[1:]:
        raise SystemExit("Run with assertions and no options.")
    check()
