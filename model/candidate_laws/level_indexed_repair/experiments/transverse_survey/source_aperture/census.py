"""Predict prompt transponder replies from local order and matched native tickets."""

import gzip
import json
import sys
from graphlib import TopologicalSorter
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from read import ARMS, decode  # noqa: E402

CALLER = 7
BEACONS = (9, 18, 35, 56)


def load_books():
    return json.loads(gzip.decompress((HERE.parent / "books.json.gz").read_bytes()))


def menus(doc):
    return {"even": doc["branches"], **doc["controls"]}


def receipt_order(local, reverse):
    """Keep both endpoints of each transfer, including distinct same-credit entries."""
    events, prior, issuers = {}, {}, {}
    for h, rows in local.items():
        for k, event in enumerate(rows):
            key = (h, k)
            events[key] = event
            prior[key] = [] if k == 0 else [(h, k - 1)]
            if event[1] == "send":
                issuers[event[3]] = key
    for key, event in events.items():
        if event[1] == "receive":
            prior[key].append(issuers[event[3]])
    graph = TopologicalSorter(prior)
    graph.prepare()
    while graph.is_active():
        ready = sorted(graph.get_ready(), reverse=reverse)
        for key in ready:
            yield key[0], events[key]
        graph.done(*ready)


def predicted(doc, branch, reverse=False):
    _, local, _ = decode(doc, branch)
    # The reply bits here enumerate counterfactual *single*-beacon tests. The
    # physical service uses four distinct replies per replicate.
    challenge = set()
    replies = {}
    in_flight = {}
    caller = []
    trigger = doc["stations"][str(CALLER)][2] + 1
    for h, (credit, kind, _, ticket, _) in receipt_order(local, reverse):
        if kind == "send":
            in_flight[ticket] = (h in challenge, replies.get(h, 0))
            continue
        active, carried = in_flight.pop(ticket)
        if active:
            challenge.add(h)
            replies[h] = replies.get(h, 0) | carried | (1 << h)
        if h == CALLER:
            if credit == trigger:
                challenge.add(h)
            if credit >= trigger:
                caller.append(replies.get(h, 0) & ~(1 << CALLER))
    return caller


def members(mask):
    result = []
    while mask:
        bit = mask & -mask
        result.append(bit.bit_length() - 1)
        mask ^= bit
    return result


def first_reply(masks, beacon):
    return next((t for t, m in enumerate(masks) if (m >> beacon) & 1), None)


def enrollment(masks):
    early = members(masks[4])
    later = min(members(masks[-1] & ~masks[4]))
    return early + [later]


def classes(masks, homes):
    """Disjoint fixed enrolments for one bit per responder class, excluding 7."""
    early = set(members(masks[2]))
    next_shell = set(members(masks[4])) - early
    return early, next_shell, set(homes) - {CALLER} - early - next_shell


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Verification requires assertions")
    data = load_books()
    for gate, menu in menus(data).items():
        for arm in ARMS:
            a = predicted(data, menu[arm])
            assert a == predicted(data, menu[arm], reverse=True)
            print(
                gate,
                arm,
                [m.bit_count() for m in a],
                [first_reply(a, h) for h in BEACONS],
            )
    nominal = predicted(data, data["branches"]["00"])
    assert [nominal[t].bit_count() for t in (2, 3, 4)] == [14, 14, 35]
    assert nominal[2] == nominal[3] and nominal[2] & ~nominal[4] == 0
    people = enrollment(nominal)
    assert len(people) == 36 and first_reply(nominal, people[-1]) > 4
    print("Early cohort and late control:", people)
