"""Read transmitted clock marks without changing the funding or service rule."""

import argparse
from graphlib import CycleError, TopologicalSorter
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
EXPERIMENTS = HERE.parents[2]
sys.path[:0] = [str(EXPERIMENTS / "four_body_field"), str(HERE.parents[1])]
from books import advance_reserved, reserve, working_books
from engine import prepare, Settlement
from read import book_order, data
from geometry import decode, reachable

BASE = [0, 1, 8]
PAYER, DOOR, PAYEE = 12, 1, 23
TARGETS = [(PAYER, DOOR, j) for j in (33, 34, 35)]


def acquire(opening, batches):
    """Freeze each sender's actual native `known` before it issues."""
    bank = reserve(opening, [site for batch in batches for site in batch])
    sent_marks = {}
    for batch in batches:
        advance_reserved(bank, batch, limit=0)
        while not bank.settled:
            old_sent = bank.sent.copy()
            old_known = bank.known.copy()
            advance_reserved(bank, limit=1)
            for site, side in zip(*(bank.sent != old_sent).nonzero()):
                u, k = int(site), int(side)
                ordinal = int(bank.sent[u, k])
                assert ordinal == int(old_sent[u, k]) + 1
                assert (bank.known[u] == old_known[u]).all()
                sent_marks[u, k, ordinal] = old_known[u].tolist()
    return bank, sent_marks


def replay(opening, bank, observed):
    books = working_books(opening, bank)
    events, stamps = book_order(books, int(bank.a.sink))
    roots = (0, int(bank.a.bea))
    known = opening.known.tolist()
    issued, learnt = {}, {}
    owner_receipts = {u: {} for u in roots}
    for u, side, ordinal, receipt in events:
        ticket = u, side, ordinal
        event = (*ticket, receipt)
        v, entry, credit = stamps[event]
        if not receipt:
            assert v == u
            issued[ticket] = known[u].copy()
        else:
            known[v] = [max(a, b) for a, b in zip(known[v], issued[ticket])]
            if v in roots:
                i = roots.index(v)
                known[v][i] = credit
                assert int(bank.front[i, credit - 1]) == known[v][1 - i]
                owner_receipts[v][credit] = event
            learnt[event] = known[v].copy()
    assert issued == observed and bank.known.tolist() == known
    before, after = decode(books, int(bank.a.sink))
    return books, stamps, roots, owner_receipts, learnt, before, after


def placements(before, start, finish, clocks):
    """Which numbers of this owner's registered ticks can fall between two receipts?"""
    allowed = set()
    for a in range(len(clocks) + 1):
        for b in range(a, len(clocks) + 1):
            test = {e: list(deps) for e, deps in before.items()}
            for cut, index in ((start, a), (finish, b)):
                if index:
                    test[cut].append(clocks[index - 1])
                if index < len(clocks):
                    test[clocks[index]].append(cut)
            try:
                tuple(TopologicalSorter(test).static_order())
            except CycleError:
                continue
            allowed.add(b - a)
    assert allowed
    return sorted(allowed)


def inspect(opening, bank, observed, ordinary):
    books, stamps, roots, receipts, learnt, before, after = replay(
        opening, bank, observed
    )
    rows = []
    for ticket in TARGETS:
        if ticket not in observed:
            continue
        event = (*ticket, 1)
        assert stamps[event][0] == PAYEE
        past, future = reachable(before, event), reachable(after, event)
        owners = []
        for i, u in enumerate(roots):
            carried = observed[ticket][i]
            report = learnt[event][i]
            past_credits = [k for k, e in receipts[u].items() if e in past]
            successors = [k for k, e in receipts[u].items() if e in future]
            prior = max(past_credits, default=None)
            upper = min(successors, default=None)
            if prior is not None:
                assert prior == report
            else:
                assert report <= opening.credit[u]
            upper_event = None if upper is None else list(receipts[u][upper][:3])
            owners.append(
                dict(
                    station=u,
                    sent=carried,
                    knownOnReceipt=report,
                    latestPostopeningPredecessor=prior,
                    firstFollowingCredit=upper,
                    followingTicket=upper_event,
                )
            )
        rows.append(
            dict(
                ticket=list(ticket),
                issuerEntryCredit=list(stamps[(*ticket, 0)][1:]),
                payeeEntryCredit=list(stamps[event][1:]),
                owners=owners,
            )
        )
    origin = {}
    for u in roots:
        origin[u] = dict(
            opening=int(opening.credit[u]),
            receipts=[
                dict(credit=k, ticket=list(e[:3]), ordinary=e in ordinary)
                for k, e in sorted(receipts[u].items())
            ],
        )
    intervals = []
    examples = []
    for a, b in pairwise(rows):
        start = (*a["ticket"], 1)
        finish = (*b["ticket"], 1)
        later = reachable(after, start)
        earlier = reachable(before, finish)
        assert finish in later
        clocks = {}
        for u in roots:
            readings = sorted(receipts[u].items())
            evidence = {}
            for name, flag in (("ordinary", True), ("excess", False)):
                selected = [(k, e) for k, e in readings if (e in ordinary) == flag]
                forced = [k for k, e in selected if e in later & earlier]
                allowed = placements(before, start, finish, [e for k, e in selected])
                assert allowed[0] == len(forced)
                evidence[name] = dict(forcedCredits=forced, compatibleCounts=allowed)
            clocks[u] = evidence
        intervals.append(
            dict(fromOrdinal=a["ticket"][2], toOrdinal=b["ticket"][2], clocks=clocks)
        )
    # Test simultaneous placements of every ordinary tick on both clocks.
    if rows:
        first, second = [(*r["ticket"], 1) for r in rows[:2]]
        ordinary_clock_events = [
            e for u in roots for e in receipts[u].values() if e in ordinary
        ]
        for mode in ("beforeFirst", "betweenFirstAndSecond"):
            deps = {e: list(preds) for e, preds in before.items()}
            for e in ordinary_clock_events:
                if mode == "beforeFirst":
                    deps[first].append(e)
                else:
                    deps[e].append(first)
                    deps[second].append(e)
            try:
                tuple(TopologicalSorter(deps).static_order())
            except CycleError:
                continue
            examples.append(mode)
    return rows, origin, intervals, examples, books


def run():
    opening = Settlement(
        prepare(level=0, seed=2713, stock=4, placement=1, reverse_priority=True)
    ).advance()
    frozen = data(HERE.parent / "held-forecast.json.gz")
    raw_flights = data(HERE.parent / "held-flights.json.gz")
    scan = next(s for s in raw_flights["scans"] if s["source"] == PAYER)
    assert [x[:3] for x in frozen["paths"][str(PAYER)] if x[:2] == [PAYER, DOOR]] == [
        list(k) for k in TARGETS
    ]
    dark, seen = acquire(opening, [BASE])
    dark_books = working_books(opening, dark)
    ordinary = set(book_order(dark_books, int(opening.a.sink))[0])
    probes = {}
    for label, batches in (
        ("dark", None),
        ("joint", [BASE + [PAYER]]),
        ("serial", [BASE, [PAYER]]),
    ):
        bank, sent = (dark, seen) if batches is None else acquire(opening, batches)
        rows, origin, intervals, examples, books = inspect(
            opening, bank, sent, ordinary
        )
        assert len(rows) == (0 if label == "dark" else 3)
        for u, book in books.items():
            dark_suffix = frozen["reference"].get(u, "")
            expected = dark_suffix
            if label == "joint":
                expected = scan["joint"].get(u, "")
            if label == "serial":
                expected = dark_suffix + scan["serial"].get(u, "")
            assert book["words"] == expected
        probes[label] = dict(
            targets=rows,
            origins=origin,
            intervals=intervals,
            jointPlacementsOfAllOrdinaryOwnerTicks=examples,
        )
    for u, dark_clock in probes["dark"]["origins"].items():
        for label in ("joint", "serial"):
            same = [r for r in probes[label]["origins"][u]["receipts"] if r["ordinary"]]
            assert same == dark_clock["receipts"]
    bea = int(opening.a.bea)
    bank, sent = acquire(opening, [[0] * 6 + [bea] * 6])
    _, stamps, roots, _, learnt, _, _ = replay(opening, bank, sent)
    controls = []
    for i, u in enumerate(roots):
        v = roots[1 - i]
        contacts = []
        for k, marks in sent.items():
            if k[0] == u and int(bank.a.near[u, k[1]]) == v:
                contacts.append(
                    dict(
                        ticket=list(k),
                        issuerCredit=stamps[k + (0,)][2],
                        issuedMark=marks[i],
                        receivedMark=learnt[k + (1,)][i],
                    )
                )
        contacts.sort(key=lambda item: item["ticket"][2])
        assert all(
            r["issuerCredit"] == r["issuedMark"] == r["receivedMark"] for r in contacts
        )
        assert (
            contacts[-1]["issuedMark"] > contacts[0]["issuedMark"] >= opening.credit[u]
        )
        controls.append(
            dict(
                sender=u,
                receiver=v,
                openingCredit=int(opening.credit[u]),
                contacts=contacts,
            )
        )
    return dict(
        seed=2713,
        originNames=dict(Ada=0, Bea=bea),
        planSHA256=sha256((HERE / "PLAN.md").read_bytes()).hexdigest(),
        trials=probes,
        directPositiveControl=controls,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    result = run()
    raw = json.dumps(result, indent=2) + "\n"
    out = HERE / "marks.json"
    if args.record:
        out.write_text(raw)
    assert out.read_text() == raw
    for label, t in result["trials"].items():
        print(
            label,
            [
                [
                    (s["sent"], s["knownOnReceipt"], s["firstFollowingCredit"])
                    for s in e["owners"]
                ]
                for e in t["targets"]
            ],
        )
