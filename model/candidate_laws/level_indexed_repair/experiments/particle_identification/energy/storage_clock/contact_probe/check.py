"""Certify the dated source occupation, sealed pair and destructive work control."""

import argparse
from collections import defaultdict
import gzip
from itertools import combinations
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
PAIRS = list(combinations(range(5), 2))


def tickets(shot, roster):
    grants = {(u, v): sum(ns) for u, v, ns in shot["grants"]}
    tracks, sent, received = {}, defaultdict(list), defaultdict(list)
    for k, tape in shot["books"].items():
        u, row = int(k), roster[k]
        stock, hand, mask = row["stock"], row["hand"], row["mask"]
        if u == 18 and shot["mode"] == "muted":
            mask = 0
        record = []
        for i, byte in enumerate(bytes.fromhex(tape)):
            stock += grants.pop((u, i), 0)
            side, label = byte & 7, byte >> 3
            if side < 3:
                assert side == hand and stock >= 2 and mask == label
                other = row["doors"][side]
                sent[u, other].append(label)
                stock -= 1
                kind = "issue"
                hand = (hand+1) % 3
            else:
                other = row["priority"][side-3]
                received[other, u].append(label)
                stock += 1
                kind = "receipt"
            record.append((kind, other, label, stock, mask))
            if kind == "receipt":
                mask |= label
        tracks[u] = record
    assert sent == received and not grants
    return tracks


def verify(shot, roster):
    tracks = tickets(shot, roster)
    mode, order = shot["mode"], shot["order"]
    clock = [(kind, home) for kind, home, *_ in tracks[0]]
    assert clock.count(("receipt", 3)) == 13
    assert len(tracks[3]) == 40  # 39 reference issues, then one probe receipt from 0
    pilot = clock.index(("issue", 7))
    assert clock[:pilot].count(("receipt", 7)) == (mode != "blank")
    if mode != "blank":
        ack = clock.index(("receipt", 7))
        assert clock[ack+1:pilot] == [("receipt", 3)] * shot["wait"]
    assert [peer for kind, peer in clock if kind == "issue"] == [7, 3, 5, 7]
    assert ("receipt", 5) in clock[pilot+1:clock.index(("issue", 3))]

    K = {"double": 3, "substitute": 1, "blank": 0}.get(mode, 2)
    funded_locally = [ns for u, _, ns in shot["grants"] if u == 7]
    assert funded_locally == ([[1]] if mode == "substitute" else [])
    hold = {0, 1} if mode == "substitute" else {max(0, K-1)}
    pre = tracks[7][:shot["probeEnd"]]
    probe = [0, 16] if order == "0-first" else [16, 0]
    expected = [("receipt", 18)] * K + ([("issue", 0)] if K else [])
    assert [(k, u) for k, u, *_ in pre] == expected + [("receipt", u) for u in [0, *probe]]
    assert shot["stockAtPilot"] == (pre[len(expected)-1][3] if K else 0)
    assert pre[-1][3] == shot["trap"]["stock"] == shot["stockAtPilot"] + 3
    # Check the writer, its own credit, the label payload and matching local entry.
    history = shot["trap"]["history"]
    assert len(history) == len(pre)+1 and history[0]["stock"] == 0
    credit, originals = 0, []
    for event, (kind, _, label, _, prev) in zip(history[1:], pre, strict=True):
        assert event["packetLabels"] == label
        assert event["kind"] == ("credit" if kind == "receipt" else "debit")
        if kind == "receipt":
            credit += 1
            joined = prev | label
            if joined != prev and joined.bit_count() == 2:
                pair = tuple(i for i in range(5) if joined & (1 << i))
                assert tuple(event["original"]["sources"]) == pair
                assert event["original"]["writer"] == history[0]["owner"]
                assert event["original"]["writerCredit"] == credit
                page = (credit << 32) | 8
                assert shot["trap"]["pages"][PAIRS.index(pair)] == page
                originals.append((pair, credit, page))
                continue
        assert "original" not in event
    assert len(originals) == 1
    pair, stamp, page = originals[0]
    marked = mode not in ("blank", "muted")
    assert pair == ((0, 1 if order == "0-first" else 2) if marked else (1, 2))
    assert stamp == K + (2 if marked else 3)
    debits = tracks[7][len(pre):]
    assert all(kind == "issue" for kind, *_ in debits)
    assert len(debits) == shot["withdrawals"] == pre[-1][3]-1 and debits[-1][3] == 1
    assert any(e[:2] == ("receipt", 7) for e in tracks[16])
    if marked:
        # Other pages can survive too. Inspect the page generated at 7.
        assert shot["pagesAt16"][PAIRS.index(pair)] == page
    # The original cohort is the surviving source occupancy immediately
    # after acknowledgement. Later probe inputs are outside this cohort.
    possible_left = set(hold)
    balance = pre[-1][3]
    for _ in debits:
        possible_left = {count - is_member for count in possible_left for is_member in (0, 1)
                         if (is_member == 1 and count) or (is_member == 0 and balance > count)}
        balance -= 1
    return dict(pair=list(pair), writerCredit=stamp, withdrawals=len(debits),
                originalAtRead=sorted(hold), originalAfterWithdrawal=sorted(possible_left),
                guaranteedExtracted=max(0, min(hold)-max(possible_left)))


def check():
    panels = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    assert [p["reverse"] for p in panels] == [False, True]
    reports = []
    for panel in panels:
        shots = panel["shots"]
        assert len(shots) == 40
        live, histories, examples = set(), defaultdict(set), {}
        other_books, own_books = set(), set()
        seen = set()
        for s in shots:
            data = verify(s, panel["roster"])
            mode, order, wait = s["mode"], s["order"], s["wait"]
            assert (mode, order, wait) not in seen
            seen.add((mode, order, wait))
            if mode == "science":
                live.add(s["liveDigest"])
                histories[order].add(json.dumps(s["trap"], sort_keys=True))
                other_books.add(s["otherBooksDigest"])
                clock = bytes.fromhex(s["books"]["0"])
                pilot = next(i for i,w in enumerate(clock) if w & 7 < 3)
                own_books.add(clock[:pilot])
            if wait == 6:
                examples.setdefault(mode, {})[order] = data
        assert len(live) == 1 and all(len(h) == 1 for h in histories.values())
        assert len(own_books) == 14 and len(other_books) == 1
        assert len(set.union(*histories.values())) == 2
        assert seen == {(mode, order, n) for order in ("0-first", "16-first")
                        for mode, waits in (("science", range(14)), ("muted", [0, 6, 13]),
                                            ("double", [6]), ("substitute", [6]), ("blank", [6]))
                        for n in waits}
        assert examples["double"]["0-first"]["guaranteedExtracted"] == 1
        reports.append(dict(trialsPerPriority=len(shots), commonLiveCuts=len(live),
                            oldBooksAt0=len(own_books), allOtherOldBooks=len(other_books),
                            waitValues=14, distinctTrapReadingsPerOrder=1, examples=examples))
    assert reports[0] == reports[1]
    return reports[0]


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions")
    raw = json.dumps(check(), indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print("Both priorities pass the in-trap pair and scientific-withdrawal controls.")
