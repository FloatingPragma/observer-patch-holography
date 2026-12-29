"""Read all mutual tickets at 13 and 26 on the gravity team's ordinary grant 36."""

import argparse
from fractions import Fraction
from itertools import pairwise
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
BRIDGE = runpy.run_path(str(HERE.parent / "read.py"))
PEERS = {13: 26, 26: 13}


def local_book(home, state, flights):
    """Read one notebook without knowing the order in the other notebook."""
    peer = PEERS[home]
    credit = state["credit"]
    sent = list(state["sent"])
    contacts = {"sent": [], "received": []}
    for n, flight in enumerate(flights, 1):
        for word in bytes.fromhex(flight.get(str(home), "")):
            port = word & 7
            payload = word >> 3
            if port < 3:
                sent[port] += 1
                if n == 36 and state["near"][port] == peer:
                    contacts["sent"].append(((home, port, sent[port]), credit, payload))
            else:
                assert port < 6
                credit += 1
                if n == 36 and state["priority"][port - 3] == peer:
                    contacts["received"].append((credit, payload))
    return contacts


def mutual_contacts(sites, flights, legs):
    books = {h: local_book(h, sites[h], flights[:36]) for h in PEERS}
    paired = {}
    for payer, receiver in PEERS.items():
        for send, arrived in zip(
            books[payer]["sent"], books[receiver]["received"], strict=True
        ):
            ticket, outgoing, payload = send
            incoming, accepted = arrived
            assert accepted == payload
            paired[ticket] = (outgoing, incoming)

    contacts = []
    for i, (ticket, issue, receipt) in enumerate(legs):
        payer = issue[0]
        if payer not in PEERS or receipt is None or receipt[0] != PEERS[payer]:
            continue
        assert paired.pop(ticket) == (issue[2], receipt[2])
        contacts.append(dict(leg=i, ticket=list(ticket), sent=issue[2],
                             receiver=receipt[0], arrived=receipt[2]))
    assert not paired
    assert [(c["ticket"], c["sent"], c["arrived"]) for c in contacts] == [
        ([26, 2, 655], 1960, 1968), ([13, 0, 658], 1970, 1961),
        ([26, 2, 656], 1963, 1971), ([13, 0, 659], 1973, 1964),
        ([26, 2, 657], 1966, 1974), ([13, 0, 660], 1976, 1967),
    ]
    return contacts


def stationary_witness(legs, contacts, direct_send_times):
    """Exhibit possible stationary worldlines in a freely chosen Minkowski chart."""
    # Issue and receipt are separate events, including those where one home
    # receives and forwards on the same credit. The boundary exit has no receipt.
    last = 2 * (len(legs) - 1)
    anchors = [(0, Fraction(-1))]
    for contact, send_time in zip(contacts, direct_send_times, strict=True):
        request = contact["leg"] * 2
        anchors.extend([(request, Fraction(send_time)),
                        (request + 1, send_time + Fraction(1, 2))])
    anchors.append((last, Fraction(direct_send_times[-1] + 2)))
    times = [None] * (last + 1)
    for (start, first), (end, final) in pairwise(anchors):
        assert end > start and final > first
        step = (final - first) / (end - start)
        for k in range(start, end + 1):
            times[k] = first + step * (k - start)
    shortest = min(b - a for a, b in pairwise(times))
    homes = sorted({issue[0] for _, issue, _ in legs})
    # All clocks are at rest at distinct fixed positions. With c=1 their
    # maximum separation is less than the shortest time for any transfer.
    x = {h: shortest * i / (2 * len(homes)) for i, h in enumerate(homes)}
    assert shortest > 0
    for i, (_, issue, receipt) in enumerate(legs):
        if receipt:
            assert abs(x[issue[0]] - x[receipt[0]]) <= times[2*i+1] - times[2*i]
    periods = {}
    for home in PEERS:
        tick = [times[2*c["leg"] + 1] for c in contacts if c["receiver"] == home]
        periods[home] = [b - a for a, b in pairwise(tick)]
    return periods


def verify():
    sites, flights, _, legs, _ = BRIDGE["source"]()
    assert sum(receipt is not None for _, _, receipt in legs) == 2809
    contacts = mutual_contacts(sites, flights, legs)
    for first, reply in pairwise(contacts):
        assert first["receiver"] == reply["ticket"][0]
        assert first["ticket"][0] == reply["receiver"]
        # Check the caller actually STARTED the outer gap at a receipt before
        # sending on that credit. No zero-duration receipt/issue is assumed.
        caller = first["ticket"][0]
        prior = legs[first["leg"] - 1][2]
        assert prior[0] == caller and prior[2] == first["sent"]
        assert reply["arrived"] - first["sent"] == 1
        assert reply["sent"] - first["arrived"] == 2
    for home in PEERS:
        dates = [c["arrived"] for c in contacts if c["receiver"] == home]
        assert [b - a for a, b in pairwise(dates)] == [3, 3]
    even = stationary_witness(legs, contacts, [0, 1, 2, 3, 4, 5])
    stretched = stationary_witness(legs, contacts, [0, 1, 2, 3, 6, 7])
    assert all(periods == [2, 2] for periods in even.values())
    assert all(periods == [2, 4] for periods in stretched.values())
    return contacts


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--json", action="store_true", help="print the six matched tickets")
    contacts = verify()
    if parser.parse_args().json:
        print(json.dumps(contacts, indent=2))
    else:
        print("Six mutual contacts. Each of five round trips encloses two peer credits in one caller credit.")
        print("Both stationary controls fit all 2,809 arrivals. Selected periods are (2, 2) or (2, 4).")
