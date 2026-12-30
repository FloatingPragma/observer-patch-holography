"""Pair two grants through the signed books and compare the observers' local indices."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PREP = run_path(str(HERE / "forecast.py"))


clock_order = run_path(str(HERE / "clock_order.py"))


def decode(record, stock, roster, reverse_choices=False):
    books = {int(key): bytes.fromhex(tape) for key, tape in record["books"].items()}
    grants = {
        int(key): {cut: amounts for cut, *amounts in cuts}
        for key, cuts in record["grants"].items()
    }
    next_edge, sent, received, roots = {}, {}, {}, []
    choices = []
    for home in sorted(books.keys() | grants.keys()):
        resident = stock[home]
        pending = []
        issue_number, receipt_number = Counter(), Counter()
        credits = 0
        tape = books.get(home, b"")
        admissions = grants.get(home, {})
        assert all(0 <= cut <= len(tape) for cut in admissions)
        for cut in range(len(tape) + 1):
            arrivals = []
            for n, amount in enumerate(admissions.get(cut, [])):
                assert amount == 1
                grant = ("grant", home, cut, n)
                arrivals.append(grant)
                roots.append(grant)
            if cut < len(tape):
                op = tape[cut]
                assert 0 <= op < 6
                if op >= 3:
                    payer = roster[home][1][op - 3]
                    receipt_number[payer] += 1
                    credits += 1
                    ticket = (payer, home, receipt_number[payer])
                    received[ticket] = (cut + 1, credits)
                    arrivals.append(ticket)
            for item in arrivals:
                if resident:
                    pending.append(item)
                else:
                    next_edge[item] = None
                    resident = 1
            if cut < len(tape) and op < 3:
                dest = roster[home][0][op]
                issue_number[dest] += 1
                ticket = (home, dest, issue_number[dest])
                assert pending
                if len(pending) > 1:
                    choices.append((home, cut + 1))
                predecessor = pending.pop(-1 if reverse_choices else 0)
                next_edge[predecessor] = ticket
                sent[ticket] = (cut + 1, credits)
        assert not pending
    assert sent.keys() == received.keys()
    journeys, used = {}, set()
    for grant in roots:
        edges = []
        at = next_edge[grant]
        while at is not None:
            assert at not in used
            used.add(at)
            edges.append(at)
            at = next_edge[at]
        assert grant[1] not in journeys
        journeys[grant[1]] = edges
    assert used == sent.keys()
    return journeys, choices, sent, received


def route(grant, edges):
    homes = [grant]
    for payer, dest, _ in edges:
        assert homes[-1] == payer
        homes.append(dest)
    return homes


def comparison(edges, paired, payer, dest):
    tickets = []
    for journey in edges:
        matches = [e for e in journey if e[:2] == (payer, dest)]
        assert len(matches) == 1
        tickets.append(matches[0])
    old, new = map(paired.__getitem__, tickets)
    return tuple(b - a for a, b in zip(old, new))


def main():
    stock, _, roster, _, _ = PREP["survey"]()
    records = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    forecasts = json.loads((HERE / "forecast.json").read_text())
    archived = PREP["BASE"]["load_file"](PREP["FREE"] / "held.json.gz")["202/1477"]["5/96/9"]
    assert set(records) == set(forecasts) == set(PREP["ARMS"])
    assert records["blank"]["books"] == archived
    blank, choices, _, _ = decode(records["blank"], stock, roster)
    assert not choices
    original = route(9, blank[9])
    for arm, record in records.items():
        assert record["books"] == forecasts[arm]
        expected_grants = {"9": [[0, 1]]}
        trigger = PREP["ARMS"][arm]
        if trigger:
            site, tape = trigger
            assert bytes.fromhex(record["books"][str(site)])[:len(tape)] == bytes(tape)
            expected_grants[str(site)] = [[len(tape), 1]]
        assert record["grants"] == expected_grants
        jobs, choices, sent, received = decode(record, stock, roster)
        bounds = clock_order["verify"](arm, record["books"], sent, received)
        print(arm, "affine period ratio bounds (lower, upper):", bounds)
        other, *_ = decode(record, stock, roster, reverse_choices=True)
        sites = {u: route(u, steps) for u, steps in jobs.items()}
        if arm == "blank":
            assert len(original) == 37 and original[-1] == 329
            assert sum(e[:2] == (35, 18) for e in sent) == 1
        elif arm == "early":
            assert (35, 2) in choices
            assert sites[9] != route(9, other[9])
            print("Early admission gives competing science continuations",
                  sites[9][:5], route(9, other[9])[:5])
        else:
            assert not choices and jobs == other
            if arm == "late":
                assert sites[9][:5] == original[:5] and sites[9] != original
                print("Later admission preserves the first four transfers. Science ends at",
                      sites[9][-1], "and the paid pilot ends at", sites[18][-1])
                continue
            assert arm == "passage" and sites[9] == original and sites[35][-1] == 188
            # Science must reproduce the order and signs of the entire earlier original book.
            filtered = {}
            for e in jobs[9]:
                u, v, _ = e
                filtered.setdefault(u, []).append((sent[e][0], roster[u][0].index(v)))
                filtered.setdefault(v, []).append((received[e][0], 3 + roster[v][1].index(u)))
            assert {str(u): bytes(op for _, op in sorted(seq)).hex()
                    for u, seq in filtered.items()} == archived
            seq = [jobs[9], jobs[35]]
            for u, v, expected in ((35, 18, ((5, 2), (4, 2))),
                                   (18, 35, ((6, 3), (7, 3)))):
                measured = (comparison(seq, sent, u, v), comparison(seq, received, u, v))
                assert measured == expected
                print(f"{u} -> {v}: (page gap, credit gap) at sender and receiver", measured)
            print("Separated passages preserve all", len(jobs[9]),
                  "science transfers and resolve", len(jobs[35]), "ordinary pilot transfers.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
