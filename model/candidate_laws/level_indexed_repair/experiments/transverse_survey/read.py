"""Read each working ticket twice, on the independent clocks at its two ends."""

import gzip
import json
from collections import Counter, defaultdict
from pathlib import Path

HERE = Path(__file__).resolve().parent
ARMS = ("00", "01", "10", "11")


def decode(doc, branch):
    sites = {int(h): row for h, row in doc["stations"].items()}
    whole, local, contacts = {}, {}, defaultdict(dict)
    issued, received = {}, {}
    for h, (near, priority, credit, debit, sent) in sites.items():
        words = bytes.fromhex(branch["words"].get(str(h), ""))
        whole[h] = words
        local[h] = []
        issue_seq = list(sent)
        received_count = Counter()
        for entry, w in enumerate(words, start=credit + debit + 1):
            op, mask = w % 8, w >> 3
            if op < 3:
                v = near[op]
                issue_seq[op] += 1
                ticket = (h, op, issue_seq[op])
                event = (credit, "send", v, ticket, mask)
                assert ticket not in issued
                issued[ticket] = (v, mask)
            else:
                credit += 1
                v = priority[op - 3]
                side = sites[v][0].index(h)
                received_count[v] += 1
                ticket = (v, side, sites[v][4][side] + received_count[v])
                event = (credit, "receive", v, ticket, mask)
                assert ticket not in received
                received[ticket] = (h, mask)
            local[h].append(event)
            link = tuple(sorted((h, v)))
            contacts[link].setdefault(h, []).append((entry, event))
    assert {k: rec for k, rec in issued.items() if rec[0] != doc["sink"]} == received
    assert len(issued) - len(received) == 9
    return whole, local, contacts


def sensitive(readouts):
    """For each observer or link, which of the two source switches affects its reading?"""
    keys = set.union(*(set(book) for book in readouts.values()))
    first, second = set(), set()
    for key in keys:
        a, b, c, d = [readouts[k].get(key) for k in ARMS]
        if a != c or b != d:
            first.add(key)
        if a != b or c != d:
            second.add(key)
    return first, second


def clock_products(doc, local):
    pay = next(e for e in local[7] if e[1:3] == ("send", 18))
    start = next(e for e in local[18] if e[1:3] == ("receive", 7))
    assert pay[3] == start[3] == (7, 2, 638)
    elapsed7 = pay[0] - doc["stations"]["7"][2]
    arrivals = {
        h: next(e[0] for e in local[18] if e[1:3] == ("receive", h)) for h in (9, 35)
    }
    closing = next(e[0] for e in local[18] if e[1:3] == ("send", 7))
    assert all(start[0] < c <= closing for c in arrivals.values())
    return [
        elapsed7,
        start[0],
        arrivals[9],
        arrivals[35],
        elapsed7 * (arrivals[9] - start[0]),
        elapsed7 * (arrivals[35] - start[0]),
    ]


def analyze(doc):
    baseline = json.loads(
        (HERE.parent / "source_clock_gravity/concurrent.json").read_bytes()
    )
    assert doc["opening"] == baseline["root"]
    words, counts, participants, edges, clocks = {}, {}, {}, {}, {}
    for arm in ARMS:
        branch = doc["branches"][arm]
        old = baseline["measurements"][arm]
        assert branch["releases"] == old["releases"]
        words[arm], local, edges[arm] = decode(doc, branch)
        counts[arm] = {
            h: (sum(e[1] == "send" for e in rows), sum(e[1] == "receive" for e in rows))
            for h, rows in local.items()
        }
        participants[arm] = {h: bool(v[1]) for h, v in counts[arm].items()}
        for h in (18, 48):
            assert branch[f"marks{h}"] == old[f"receiver{h}RetainedMarks"]
            for new, recorded in zip(local[h], old[f"book{h}"], strict=True):
                credit, sense, peer, ticket, mask = new
                assert [credit, sense, peer, list(ticket)] == recorded[:4]
                if sense == "receive":
                    assert mask == recorded[4]
        clocks[arm] = clock_products(doc, local)
    first, second = sensitive(words)
    assert first == {0, 3, 5, 7} and second == {1, 2, 9, 11, 18, 38}
    assert not first & second
    assert sensitive(counts) == ({0, 3, 5, 7}, {1, 2, 9, 11})
    assert sensitive(participants) == (set(), set())
    assert all(sum(r.values()) == 1176 for r in participants.values())
    near = {int(h): row[0] for h, row in doc["stations"].items()}
    bridges = {(h, v) for h in first for v in near[h] if v in second}
    assert bridges == {(7, 18)}
    a, b = sensitive(edges)
    assert (7, 18) in a and (7, 18) not in b and not a & b
    assert [clocks[k][-2:] for k in ARMS] == [[1, 2], [2, 1], [2, 4], [4, 2]]
    all_edges = {tuple(sorted((h, v))) for h, n in near.items() for v in n}
    print(
        "Homes",
        len(near),
        "working/terminal contacts",
        len(all_edges),
        "touched logical contacts",
        len(set.union(*(set(e) for e in edges.values()))),
    )
    print(
        "Contacts sensitive to first source",
        len(a),
        "second",
        len(b),
        "both",
        len(a & b),
    )
    print("Home 7 elapsed, home 18 receipt and next two dates, both products", clocks)
    for gate, branches in doc["controls"].items():
        face_books = {}
        products = []
        for arm in ARMS:
            _, local, face_books[arm] = decode(doc, branches[arm])
            products.append(clock_products(doc, local)[-2:])
        expected = (
            [[p[1], p[0]] for p in [clocks[arm][-2:] for arm in ARMS]]
            if gate == "odd"
            else [[1, 2], [1, 2], [2, 4], [2, 4]]
        )
        assert products == expected
        first_edges, second_edges = sensitive(face_books)
        assert not first_edges & second_edges
        print(
            gate,
            "products",
            products,
            "two-source faces",
            len(first_edges & second_edges),
        )
    return clocks


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled")
    analyze(json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes())))
