"""Measure the registered two-receipt detector at matched total launch work."""

from collections import Counter
from itertools import zip_longest
from pathlib import Path
from runpy import run_path
import argparse
import gzip
import json

HERE = Path(__file__).resolve().parent
TICKETS = run_path(str(HERE.parents[2] / "observer_trials/tickets.py"))
SITES = (2, 63, 65, 70)
SPLITS = ((2, 65), (2, 70), (63, 65), (63, 70))
DOORS = {72: {45: "A", 65: "B"}, 12: {49: "A", 3: "B"}}


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def acquire(old):
    lab = run_path(str(HERE / "acquire.py"))["LAB"]
    base = lab["Settlement"](
        lab["prepare"](level=1, placement=1, seed=1901, stock=4)
    ).advance()
    stations = lab["np"].flatnonzero(base.a.active).tolist()
    assert base.fingerprint() == old["opening"] and base.a.sink == old["sink"]
    assert {str(u) for u in stations} == old["survey"].keys()
    for u in stations:
        assert base.stock[u] == 1
        assert old["survey"][str(u)] == dict(
            credit=int(base.credit[u]),
            debit=int(base.debit[u]),
            hand=int(base.hand[u]),
            near=base.near[u].tolist(),
            priority=base.priority[u].tolist(),
            sent=base.sent[u].tolist(),
        )

    def run(u, reverse):
        child = lab["reserve"](base, {u: 2})
        lab["advance_reserved"](child, {u: 2}, reverse=reverse)
        assert child.settled and not child.remaining
        assert all(child.stock[v] == 1 for v in stations)
        assert child.stock[base.a.sink] - base.stock[base.a.sink] == 2
        funds = [[v, cut, list(ns)] for (v, cut), ns in child.funding_log.items()]
        assert funds == [[u, int(base.credit[u] + base.debit[u]), [2]]]
        books = {}
        for v in stations:
            cut = int(base.credit[v] + base.debit[v])
            tail = child.words(v)[cut:].tobytes()
            if tail:
                books[str(v)] = tail.hex()
        return dict(funds=funds, books=books)

    trials = {}
    for u in SITES:
        trials[str(u)] = run(u, False)
        assert run(u, True) == trials[str(u)]
    return dict(opening=old["opening"], sink=old["sink"], trials=trials)


def detect(old, trial, grants):
    survey = old["survey"]
    assert trial["funds"] == [
        [u, survey[str(u)]["credit"] + survey[str(u)]["debit"], [n]]
        for u, n in sorted(Counter(grants).items())
    ]
    assert set(trial["books"]) <= set(survey)
    case = dict(
        grants=grants,
        local={k: dict(v, words=trial["books"].get(k, "")) for k, v in survey.items()},
    )
    ledger, receipts = TICKETS["books"](case, old["sink"])
    losses = 0
    for u, book in ledger.items():
        hand = survey[str(u)]["hand"]
        for e in book:
            if e["op"] < 3:
                assert e["op"] == hand
                hand = (hand + 1) % 3
                losses += e["peer"] == old["sink"]
    assert losses == len(grants)
    readings = {}
    for u, doors in DOORS.items():
        data = []
        for i, e in enumerate(ledger[u]):
            if e["op"] >= 3 and e["peer"] in doors:
                assert receipts[e["ticket"]][:2] == (u, i)
                data.append((doors[e["peer"]], e["credit"], e["ticket"]))
        readings[u] = data
    return tuple("".join(v[0] for v in readings[u]) for u in DOORS), readings


def first_difference(first, second):
    for i, (a, b) in enumerate(zip_longest(first, second, fillvalue="end"), 1):
        if a != b:
            return i, a, b
    return None


def compare(old, doubles=None):
    joins = {}
    for pair in SPLITS:
        name = "/".join(map(str, pair))
        joins[pair], _ = detect(old, old["trials"][name], pair)
    assert set(joins.values()) == {("ABABABABA", "BABABA")}
    singles = {}
    for u in SITES:
        singles[u], _ = detect(old, old["trials"][str(u)], [u])
        assert singles[u][0][:2] == ("AA" if u in (2, 63) else "BA")
    for a, b in SPLITS:
        assert first_difference(singles[a][0], joins[a, b][0]) == (2, "A", "B")
        assert first_difference(singles[b][0], joins[a, b][0]) == (1, "B", "A")
    print("72 and 12, narrow words. Split", joins, "single", singles)
    if doubles is None:
        return
    assert (doubles["opening"], doubles["sink"]) == (old["opening"], old["sink"])
    assert set(doubles["trials"]) == set(map(str, SITES))
    ref = next(iter(joins.values()))
    prefix_misses, full_matches = [], []
    for u in SITES:
        words, readings = detect(old, doubles["trials"][str(u)], [u, u])
        if words[0][:2] == "AB":
            prefix_misses.append(u)
        if words == ref:
            full_matches.append(u)
        first = tuple(first_difference(a, b) for a, b in zip(ref, words, strict=True))
        print(
            "Double",
            u,
            words,
            "first differences from separated",
            first,
            "first two 72 receipts (label, credit, ticket)",
            readings[72][:2],
        )
    print(
        "Prospective two-receipt discriminator:",
        4 - len(prefix_misses),
        "/ 4; doubles matching AB:",
        prefix_misses,
    )
    print("Doubles matching both complete receiver words:", full_matches)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    m = p.add_mutually_exclusive_group()
    m.add_argument(
        "--record", action="store_true", help="First native archive creation."
    )
    m.add_argument(
        "--native",
        action="store_true",
        help="Reacquire and compare with existing archive.",
    )
    m.add_argument(
        "--controls",
        action="store_true",
        help="Only read existing single and split controls.",
    )
    args = p.parse_args()
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    old = load(HERE / "books.json.gz")
    path = HERE / "doubles.json.gz"
    if args.controls:
        compare(old)
    else:
        if args.native or args.record:
            raw = json.dumps(
                acquire(old), sort_keys=True, separators=(",", ":")
            ).encode()
            if args.record:
                with path.open("xb") as out:
                    out.write(gzip.compress(raw, mtime=0))
            assert raw == gzip.decompress(path.read_bytes())
        compare(old, load(path))
