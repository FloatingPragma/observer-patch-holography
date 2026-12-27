"""Tie exchanges on the Universes bench, with an explicit external ticket."""


def send(incoming, ticket, *, reverse=False):
    """Transfer units, then swap ties to a fixed representative of this total."""
    if len(incoming) != 9 or any(type(x) is not int for x in incoming):
        raise ValueError("Nine integer amounts required")
    if type(ticket) is not int or not 0 <= ticket < 9:
        raise ValueError("Choose one of nine offsets")
    order = range(8, -1, -1) if reverse else range(9)
    combined = [2*x for x in incoming]
    while True:
        i = max(order, key=combined.__getitem__)
        j = min(order, key=combined.__getitem__)
        if combined[i]-combined[j] < 2:
            break
        combined[i] -= 1
        combined[j] += 1
    # Visit one door per side before returning to the same side.
    # Place the larger amounts first. Only cost-neutral transfers remain.
    walk = (0, 3, 6, 1, 4, 7, 2, 5, 8)
    walk = walk[ticket:] + walk[:ticket]
    for k, i in enumerate(walk):
        for j in walk[k+1:]:
            if combined[i] < combined[j]:
                combined[i] += 1
                combined[j] -= 1
                break
    return tuple(y-x for x, y in zip(incoming, combined, strict=True))


def exchange(near, packets, tickets):
    """Give each home a ticket, and route its signed offers as on the bench."""
    if len(packets) != len(near) or len(tickets) != len(near):
        raise ValueError("One incoming list and ticket per home")
    answers = [send(row, ticket) for row, ticket in zip(packets, tickets, strict=True)]
    return [tuple(answers[j][3*near[j].index(i)+d] for j in row for d in range(3))
            for i, row in enumerate(near)]


def return_histogram(near, home, pulse=1):
    """Enumerate all side choices through the second exchange and return to the initial home."""
    from collections import Counter
    from fractions import Fraction
    from itertools import product

    hits = Counter()
    # Incoming along the first contact. The three offsets modulo three
    # represent three equiprobable tickets each for a detector summing doors.
    initial = [(0,)*9 for _ in near]
    initial[home] = (pulse,) + (0,)*8
    for first in range(3):
        tickets = [0]*len(near)
        tickets[home] = first
        rows = exchange(near, initial, tickets)
        for draws in product(range(3), repeat=3):
            tickets = [0]*len(near)
            for i, ticket in zip(near[home], draws, strict=True):
                tickets[i] = ticket
            received = exchange(near, rows, tickets)
            hits[sum(received[home])] += 1
    return {k: Fraction(v, hits.total()) for k, v in sorted(hits.items())}
