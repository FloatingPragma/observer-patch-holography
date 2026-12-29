"""Cover one twelve-turn diamond by strict interiors of two-turn diamonds."""

from bisect import bisect_right
from collections import defaultdict
from heapq import heapify, heappop, heappush
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
BOOKS = runpy.run_path(str(HERE / "books.py"))


def diamond(book, origin):
    ends = book.past(origin, 39)
    return {(u, i) for u, t in ends.items() for i in range(1, t+1)
            if book.stamp(origin, u, i) >= 3}


def comparisons(book, sites, origin):
    """Match intervals at two ends of each repeated, directed payment.

    If the time from the payer's last close to the receiver's next
    (inclusive) close is constant on a directed link, subtracting two
    observations identifies the intervening durations at the two ends.
    """
    adj = defaultdict(set)
    for v in sites:
        earlier = {}
        for j, pos in enumerate(book.receipts[v][:48]):
            u, issue = book.sender(v, pos)
            if u not in sites:
                continue
            paid = bisect_right(book.receipts[u], issue)
            if not paid or paid % 3 or paid > 48:
                continue
            a, b = paid//3, 1+j//3
            if earlier.get(u) == (a-1, b-1):
                adj[u, a-1].add((v, b-1))
                adj[v, b-1].add((u, a-1))
            earlier[u] = a, b
    stack = [(origin, 1)]
    found = set(stack)
    while stack:
        for edge in adj[stack.pop()]:
            if edge not in found:
                found.add(edge)
                stack.append(edge)
    return found


def interiors(book, parent):
    """Sufficient paths only. Each witness is local or uses two paid links."""
    sites = {u for u, i in parent}
    pool = defaultdict(set)

    def enclose(event, v, lo, hi):
        for k in range(max(1, hi-2), min(14, lo)+1):
            pool[v, k].add(event)

    for u, i in parent:
        enclose((u, i), u, (i-1)//3, i//3+1)
        pos = book.position(u, i)
        v, issue = book.sender(u, pos)
        if v not in sites:
            continue
        lo = bisect_right(book.receipts[v], issue)//3
        for j, reply in enumerate(book.receipts[v][:48], 1):
            if (reply > issue and book.incoming[v][reply][0] == u
                    and book.sender(v, reply)[1] > pos):
                enclose((u, i), v, lo, (j+2)//3)
                break
    return pool


def choose(parent, pool):
    """A sufficient finite cover. No optimality claim."""
    heap = [(-len(row), p) for p, row in pool.items()]
    heapify(heap)
    needed = set(parent)
    proof = {}
    while needed:
        assert heap, "Found an uncovered receipt"
        neg, p = heappop(heap)
        marked = pool[p] & needed
        if not marked:
            continue
        if len(marked) < -neg:
            heappush(heap, (-len(marked), p))
            continue
        proof[p] = marked
        needed -= marked
    return proof


def verify(book, parent, proof):
    """Recheck each inclusion from matched tickets going out from the tips."""
    covered = set()
    for (v, k), row in proof.items():
        first = book.position(v, 3*k)
        last = book.position(v, 3*(k+2))
        assert 1 <= k <= 14
        for u, i in row:
            here = book.position(u, i)
            if u == v:
                assert first < here < last
            else:
                # Earlier tip -> issue at v -> receipt at u. The return
                # issue at u must be strictly after that receipt.
                sent = [p for p in book.outgoing[v][u] if first < p < last]
                assert book.sender(u, here) in [(v, p) for p in sent]
                # The return can itself be the upper tip. The receipt
                # we cover is strictly earlier than the return issue.
                assert any(first < p <= last and book.incoming[v][p][0] == u
                           and book.sender(v, p)[1] > here for p in book.receipts[v])
            covered.add((u, i))
    assert covered == parent


def check(key):
    data = BOOKS["load"](key)
    book = BOOKS["Books"](data)
    origin = data["mounting"]["origin"]
    parent = diamond(book, origin)
    sites = {u for u, i in parent}
    assert (origin, 3) in parent and (origin, 39) in parent
    joined = comparisons(book, sites, origin)
    assert joined == {(u, k) for u in sites for k in range(1, 16)}
    proof = choose(parent, interiors(book, parent))
    verify(book, parent, proof)
    assert 2*len(proof) < 6**4
    return len(parent), len(sites), len(proof)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for name in ("3", "reverse", "2", "4", "202"):
        print(name, check(name))
