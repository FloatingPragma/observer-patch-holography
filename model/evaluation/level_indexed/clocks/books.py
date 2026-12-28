"""Read the signed boundaries and occupied layers from paid entries.

A local event is (register, byte offset). Its owner, direction, peer and
five-bit payload are the only inputs used here beyond the contact chart.
The final resident condition is checked separately from the reader.
"""

from collections import defaultdict
from graphlib import TopologicalSorter
from itertools import pairwise


def meter(books, region):
    """Only boundary registers contribute signed readings. No sorting."""
    return sum(sign for i in region for peer, sign in books[i] if peer not in region)


def decode(near, words, reverse=False):
    """Return local (peer, sign) books and the issuer of each credit."""
    n = len(near)
    assert len(words) == n
    books, debits, credits = [], defaultdict(list), defaultdict(list)
    for i, row in enumerate(words):
        peers = sorted((j for j in near[i] if j < n), reverse=reverse)
        assert len(near[i]) == 3 and len(set(peers)) == len(peers)
        assert all(i in near[j] and i%2 != j%2 for j in peers)
        local = []
        previous = -1
        for k, byte in enumerate(row):
            slot = byte & 7
            if slot < 3:
                j = near[i][slot]
                local.append((j, 1))
                if j < n:
                    debits[i, j].append((i, k))
                previous = -1
            else:
                assert previous < slot-3 < len(peers)
                previous = slot-3
                j = peers[previous]
                local.append((j, -1))
                credits[j, i].append((i, k))
        books.append(local)
    assert debits.keys() == credits.keys()
    source = {}
    for pair, offers in debits.items():
        for pay, take in zip(offers, credits[pair], strict=True):
            i, p = pay
            j, q = take
            assert words[i][p] >> 3 == words[j][q] >> 3
            source[take] = pay
    return books, source


def dependencies(books, source):
    """Local order and each debit before its matching credit."""
    order = TopologicalSorter()
    for i, row in enumerate(books):
        for k, (_, sign) in enumerate(row):
            node = (i, k)
            order.add(node)
            if k:
                order.add(node, (i, k-1))
            if sign < 0:
                order.add(node, source[node])
    return order


def certify(books, source):
    """Every signed cut has its final balance as a ceiling on every prefix."""
    net = []
    for row in books:
        local = high = 0
        for _, sign in row:
            local += sign
            high = max(high, local)
        assert local == high
        net.append(local)
    # Reject cycles even if all the final balances happen to add up.
    dependencies(books, source).prepare()
    return net


def regions(near):
    """Two nested sets around 0 on the supplied working contacts."""
    a = {0, *near[0]}
    b = a.union(*(near[i] for i in a))
    assert max(b) < len(near)
    return a, b


def layers(books, source):
    """Recover the logical layer of each *issue* without a visit trace.

    A batch takes its incoming credits and pays on one to three sides.
    An uninterrupted surplus splits a longer debit run after each triple.
    """
    starts, owner = {}, {}
    for i, row in enumerate(books):
        k, previous = 0, None
        while k < len(row):
            group = (i, k)
            parents = []
            while k < len(row) and row[k][1] == -1:
                parents.append(source[i, k])
                k += 1
            begin = k
            while k < len(row) and k-begin < 3 and row[k][1] == 1:
                owner[i, k] = group
                k += 1
            assert k > begin and k-begin >= len(parents)
            starts[group] = previous, parents
            previous = group

    order = TopologicalSorter()
    for group, (previous, parents) in starts.items():
        order.add(group, *(owner[event] for event in parents))
        if previous is not None:
            order.add(group, previous)
    grade = {}
    for group in order.static_order():
        previous, parents = starts[group]
        first = group[0]%2
        earliest = first if previous is None else grade[previous]+2
        if parents:
            dates = {grade[owner[event]]+1 for event in parents}
            assert len(dates) == 1
            h = dates.pop()
            assert h >= earliest and h%2 == first
        else:
            h = earliest
        grade[group] = h
    return {event: grade[group] for event, group in owner.items()}


def _marked_relatives(graph, event, marked):
    seen = {event}
    todo = [event]
    for node in todo:
        for other in graph.get(node, ()):
            if other not in seen:
                seen.add(other)
                todo.append(other)
    return len(marked.intersection(seen))-1


def tick_layers(books, source, grade, region):
    """Layer and possible triggering payments for each record high.

    Identify the two ends of a transfer, preserving both local orders
    inside each layer. Do not select an arbitrary total order for the rest.
    """
    before, after = defaultdict(list), defaultdict(list)
    by_layer = defaultdict(dict)
    for i, row in enumerate(books):
        events = [source.get((i, k), (i, k)) for k in range(len(row))]
        for a, b in pairwise(events):
            assert grade[a] <= grade[b]
            if grade[a] == grade[b]:
                before[b].append(a)
                after[a].append(b)
        if i in region:
            for pay, (peer, sign) in zip(events, row, strict=True):
                if peer not in region:
                    by_layer[grade[pay]][pay] = sign

    TopologicalSorter(before).prepare()
    ticks = []
    balance = 0
    for h, row in sorted(by_layer.items()):
        # Each of these boundaries lies in one lane.
        sign, = set(row.values())
        start = balance
        balance += sign * len(row)
        if balance <= len(ticks):
            continue
        marked = set(row)
        ranks = {e: range(1+_marked_relatives(before, e, marked),
                          1+len(row)-_marked_relatives(after, e, marked))
                 for e in row}
        while len(ticks) < balance:
            rank = len(ticks)+1-start
            possible = {e for e, span in ranks.items() if rank in span}
            assert possible
            ticks.append((h, possible))
    assert len(ticks) == balance
    return ticks
