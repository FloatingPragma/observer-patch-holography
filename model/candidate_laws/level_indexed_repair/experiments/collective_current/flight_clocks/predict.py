"""Forecast one excess route on a measured cleared background."""

from collections import Counter
from hashlib import sha256
import json


def closing_counts(opening, background):
    closed = {}
    for name, book in opening.items():
        words = bytes.fromhex(background.get(name, ""))
        ops = Counter(word & 7 for word in words)
        sent = [count + ops[k] for k, count in enumerate(book["sent"])]
        paid = sum(ops[k] for k in range(3))
        closed[int(name)] = dict(
            near=book["near"],
            next=(book["lastPaid"] + paid + 1) % 3,
            credit=book["credit"] + len(words) - paid,
            debit=book["debit"] + paid,
            sent=sent,
        )
    return closed


def forecast(closed, sink, source):
    """Read the closed door map and local books; the extra grant has yet to run."""
    arrivals, departures, issues = Counter(), Counter(), Counter()
    steps = []
    site = source
    while site != sink:
        book = closed[site]
        side = (book["next"] + departures[site]) % 3
        issues[site, side] += 1
        departures[site] += 1
        ordinal = book["sent"][side] + issues[site, side]
        credit = book["credit"] + arrivals[site]
        entry = credit + book["debit"] + departures[site]
        steps.append([site, side, ordinal, entry, credit])
        site = book["near"][side]
        arrivals[site] += 1
    return steps


def digest(value):
    return sha256(json.dumps(value, separators=(",", ":")).encode()).hexdigest()
