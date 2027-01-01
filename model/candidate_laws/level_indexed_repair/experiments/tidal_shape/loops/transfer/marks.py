"""Cross-check registered marks with every signed path, without service dates."""

from bisect import bisect_left
from graphlib import TopologicalSorter
from gzip import decompress
import json
from pathlib import Path
from runpy import run_path


HERE = Path(__file__).resolve().parent
HISTORY = run_path(str(HERE.parent / "history.py"))
ARMS = HISTORY["P"]["L"]["S"]


def past_receipts(books, sink):
    """Give each watched receipt a bit. Propagate full sets through the DAG."""
    prior = HISTORY["graph"](books, sink)
    receipts = {
        u: [(u, i) for i, (inc, _) in enumerate(books[u]) if inc] for u in (5, 12, 46)
    }
    bits, masks = {}, {}
    for u, events in receipts.items():
        masks[u] = 0
        for event in events:
            bits[event] = 1 << len(bits)
            masks[u] |= bits[event]
    past = {}
    for event in TopologicalSorter(prior).static_order():
        value = bits.get(event, 0)
        for prev in prior[event]:
            value |= past[prev]
        past[event] = value
    assert past.keys() == prior.keys()
    return receipts, bits, masks, past


def compare(graph, start, front, u, v, example=False):
    receipts, bits, masks, past = graph
    here, there = start[str(u)][0], start[str(v)][0]
    received, sent = front[str(u)], front[str(v)]
    # Every pre-cut mark is at most the corresponding opening credit.
    # Each post-cut ancestor set on a partner's book is a prefix.
    predicted = [(past[event] & masks[v]).bit_count() for event in receipts[u]]
    assert predicted == [max(0, value - there) for value in received]
    assert sent == sorted(sent)
    for i, (a, b) in enumerate(zip(receipts[u], receipts[u][1:])):
        # A partner receipt lies strictly inside iff it has learned the
        # start mark and its own mark has reached u by the end.
        t = here + i + 1
        first = there + 1 + bisect_left(sent, t)
        last = received[i + 1]
        enclosed = [
            there + 1 + j
            for j, event in enumerate(receipts[v])
            if past[event] & bits[a] and past[b] & bits[event]
        ]
        assert enclosed == list(range(first, last + 1))
        if example and u == 5 and t in (243, 252):
            expected = {
                (243, 12): (242, 244, 243),
                (252, 12): (250, 253, 251),
                (243, 46): (171, 175, 176),
                (252, 46): (182, 184, 184),
            }
            assert (received[i], last, first) == expected[t, v]
            assert sent[first - there - 1] == t
            print("5", t, t + 1, "peer", v, "first", first, "last", last, enclosed)
    return len(predicted)


def relay(books, row):
    """Follow the actual issues joining each chain on moved A."""
    prior = HISTORY["graph"](books, row["sink"])
    dates, credit = {}, {}
    for u in (5, 12, 27, 46):
        t = row["start"][str(u)][0]
        for i, (inc, _) in enumerate(books[u]):
            t += inc
            credit[u, i] = t
            if inc:
                dates[u, t] = (u, i)

    def follow(*chain):
        for (u, t), dest in zip(chain, chain[1:]):
            sender, i = prior[dates[dest]][-1]
            assert sender == u and credit[u, i] == t
            assert books[u][i] == (0, dest[0])

    follow((5, 243), (12, 243), (27, 193))
    follow((27, 195), (12, 244), (5, 244))
    follow((5, 252), (12, 251))
    follow((12, 252), (27, 202), (46, 184), (27, 203), (12, 253), (5, 253))


def check():
    saved = json.loads(decompress((HERE / "marks.json.gz").read_bytes()))
    n, pairs, done = 0, 0, set()
    for arm, shift, reverse, books, row in run_path(str(HERE / "read.py"))["cases"]():
        registrations = saved[ARMS[arm]][str(shift)][str(int(reverse))]
        case = arm, shift, reverse
        assert case not in done
        done.add(case)
        graph = past_receipts(books, row["sink"])
        if case == ("A", 1, False):
            relay(books, row)
        for peer in (12, 46):
            front = registrations[str(peer)]
            for u, v in ((5, peer), (peer, 5)):
                n += compare(graph, row["start"], front, u, v, case == ("A", 1, False))
            pairs += 1
    assert len(done) == 18 and pairs == 36
    print(pairs, "registrations,", n, "marks,", n - 2 * pairs, "adjacent windows")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
