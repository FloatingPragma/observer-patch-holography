"""Check the on/off windows, named local cuts and paid routes from archived books."""

import argparse
from collections import defaultdict, deque
import gzip
from hashlib import sha256
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
FIELD = HERE.parent
sys.path.insert(0, str(FIELD))
from hidden_paths import endpoints

BIT = 16
WORD_BIT = BIT << 3
CASES = {1879: (10, 115, 9, 109), 1901: (1, 124, 12, 115)}


def digest(data):
    return sha256(
        json.dumps(data, separators=(",", ":"), sort_keys=True).encode()
    ).hexdigest()


def prediction(arm):
    src, src_credit, dst, target_credit = CASES[arm["seed"]]
    parents, tickets, credits, stations = endpoints(arm)
    issue = {r["issue"][0]: t for t, r in tickets.items()}
    received = {r["receipt"][0]: t for t, r in tickets.items() if "receipt" in r}
    (source,) = [e for e in stations[src] if e in received and credits[e] == src_credit]
    (deadline,) = [
        e for e in stations[dst] if e in received and credits[e] == target_credit
    ]
    child = defaultdict(list)
    for e, ps in parents.items():
        for p in ps:
            child[p].append(e)
    work = deque([source])
    previous = {source: None}
    while work:
        current = work.popleft()
        for nxt in sorted(child[current]):
            if nxt not in previous:
                previous[nxt] = current
                work.append(nxt)
    marked_issues = {e for e in issue if e in previous}
    marked_receipts = {
        r["receipt"][0]
        for t, r in tickets.items()
        if "receipt" in r and r["issue"][0] in marked_issues
    }
    first = next((e for e in stations[dst] if e in marked_receipts), None)
    assert deadline not in previous and first is not None and first[1] > deadline[1]
    # A first tagged arrival cannot rely on another earlier arrival at dst.
    trail = []
    e = first
    while previous[e] is not None:
        p = previous[e]
        if p[0] != e[0]:
            assert issue[p] == received[e]
            trail.append(
                dict(
                    payer=p[0],
                    sendEntry=p[1],
                    sendCredit=credits[p],
                    receiptEntry=e[1],
                    receiver=e[0],
                    receiveCredit=credits[e],
                    ticket=issue[p],
                )
            )
        e = p
    return dict(
        start=source,
        disputed=deadline,
        first=first,
        firstCredit=credits[first],
        route=list(reversed(trail)),
    ), marked_issues | marked_receipts


def read_case(arm, record):
    seed = arm["seed"]
    src, source_credit, dst, target_credit = CASES[seed]
    assert seed == record["seed"] and arm["plan"] == [1, 1, 1]
    assert record["sourceBooksSHA256"] == digest(arm["books"])
    info, expected = prediction(arm)
    result = {}
    dest_books = {}
    for name, active in [("withheld", False), ("armed", True)]:
        trial = record["arms"][name]
        paid = trial["paidWords"]
        assert set(paid) == set(arm["books"])
        observed = set()
        first = None
        for u_, orig in arm["books"].items():
            u = int(u_)
            now = orig["credit"]
            offset = now + orig["debit"]
            for pos, (raw, old) in enumerate(
                zip(bytes.fromhex(paid[u_]), bytes.fromhex(orig["words"]), strict=True),
                offset + 1,
            ):
                assert (raw & 127) == (old & 127)
                if raw & 7 >= 3:
                    now += 1
                if raw & WORD_BIT:
                    observed.add((u, pos))
                    if u == dst and (raw & 7) >= 3 and first is None:
                        first = [pos, now]
        assert observed == (expected if active else set())
        assert first == trial["liveFirst"]
        assert first == ([info["first"][1], info["firstCredit"]] if active else None)
        # Check the reported switch cut and all intervening source entries.
        fire = trial["activation"]
        assert fire["selectedEntry"] == info["start"][1]
        orig = arm["books"][str(src)]
        offset = orig["credit"] + orig["debit"]
        word = bytes.fromhex(paid[str(src)])
        lo, hi = fire["selectedEntry"] - offset, fire["callbackAfterEntry"] - offset
        assert 0 < lo <= hi <= len(word) and (word[lo - 1] & 7) >= 3
        assert all((w & 7) >= 3 for w in word[lo:hi])
        assert source_credit + hi - lo == fire["callbackCredit"]
        src_record = trial["sourceRecord"]
        assert (
            src_record["version"] == fire["selectedEntry"]
            and src_record["kind"] == "credit"
        )
        assert src_record["clock"]["credit"] == source_credit

        journal = trial["destinationJournal"]
        dest_books[name] = journal
        assert [e["version"] for e in journal] == list(range(len(journal)))
        # Authenticate all paid window entries against the stored local opcodes
        # and bilateral physical ticket keys, including labels on incoming marks.
        dst_book = arm["books"][str(dst)]
        opening = dst_book["credit"] + dst_book["debit"]
        local = journal[opening + 1 :]
        scan = bytes.fromhex(paid[str(dst)])
        assert len(local) == len(scan)
        received = dst_book["credit"]
        origin_counts = defaultdict(int)
        issued = dst_book["sent"].copy()
        for e, w in zip(local, scan):
            op = w & 7
            if op < 3:
                issued[op] += 1
                assert e["kind"] == "debit" and e["contact"][1:] == [op, issued[op]]
            else:
                received += 1
                payer = dst_book["priority"][op - 3]
                other = arm["books"][str(payer)]
                side = other["near"].index(dst)
                origin_counts[payer, side] += 1
                ordinal = other["sent"][side] + origin_counts[payer, side]
                assert e["kind"] == "credit" and e["contact"] == [
                    [str(payer // 2), payer % 2],
                    side,
                    ordinal,
                ]
            assert e["clock"]["credit"] == received and e["packetLabels"] == w >> 3
        result[name] = dict(
            firstAtDestination=first,
            markedEndpointWords=len(observed),
            activation=fire,
            destinationSHA256=digest(journal),
        )
    on, off = dest_books["armed"], dest_books["withheld"]
    assert len(on) == len(off)
    earliest = next(i for i, (a, b) in enumerate(zip(on, off)) if a != b)
    assert earliest == info["first"][1] and on[:earliest] == off[:earliest]
    deadline = info["disputed"][1]
    assert deadline < earliest and on[deadline]["clock"]["credit"] == target_credit
    assert on[earliest]["packetLabels"] == (off[earliest]["packetLabels"] | BIT)
    return dict(
        seed=seed,
        funding=arm["plan"],
        source=src,
        sourceCredit=source_credit,
        sourceEntry=info["start"][1],
        receiver=dst,
        disputedCredit=target_credit,
        disputedEntry=deadline,
        equalDestinationBooksThrough=earliest - 1,
        firstMarkCredit=on[earliest]["clock"]["credit"],
        firstMarkEntry=earliest,
        route=info["route"],
        endpointWords=sum(len(b["words"]) // 2 for b in arm["books"].values()),
        results=result,
    )


def check():
    path = FIELD / "triple-records.json.gz"
    book = HERE / "books.json.gz"
    source = json.loads(gzip.decompress(path.read_bytes()))
    records = json.loads(gzip.decompress(book.read_bytes()))
    assert len(source) == len(records) == 2
    trials = [read_case(a, r) for a, r in zip(source, records, strict=True)]
    rivals = json.loads((FIELD / "hidden-paths.json").read_bytes())["trials"]
    for t, r in zip(trials, rivals, strict=True):
        (extra,) = r["witnessOnly"]["extraComparisons"]
        a, b = (r["witnessEvents"][k] for k in extra)
        assert t["seed"] == r["seed"]
        assert a == [t["source"], t["sourceEntry"]]
        assert b == [t["receiver"], t["disputedEntry"]]
    return dict(
        originalSHA256=sha256(path.read_bytes()).hexdigest(),
        switchArchiveSHA256=sha256(book.read_bytes()).hexdigest(),
        trials=trials,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    data = check()
    path = HERE / "readings.json"
    raw = json.dumps(data, indent=2) + "\n"
    if args.record:
        path.write_text(raw)
    assert json.loads(raw) == json.loads(path.read_bytes())
    for r in data["trials"]:
        print(
            r["seed"],
            r["source"],
            r["sourceCredit"],
            "->",
            r["receiver"],
            "first marked credit",
            r["firstMarkCredit"],
            "entry",
            r["firstMarkEntry"],
        )
