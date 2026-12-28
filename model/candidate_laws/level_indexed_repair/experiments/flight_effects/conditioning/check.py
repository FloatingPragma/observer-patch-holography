"""Verify passive conditioning on observer 8's retained clock-13 readings."""

from collections import Counter
from gzip import decompress
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path


ARCHIVE = Path(__file__).resolve().parents[1] / "records.json.gz"
SOURCE = "82dc8f5652a98deb4c30e5944504030641749fd422477c60a52104d55600417c"
MARK = "latestForeignCredit"


def subsets(values):
    values = sorted(values)
    for size in range(len(values) + 1):
        for selected in combinations(values, size):
            yield frozenset(selected)


def read_pairs():
    raw = decompress(ARCHIVE.read_bytes())
    assert sha256(raw).hexdigest() == SOURCE
    data = json.loads(raw)
    rows = data["observations"]["13"]
    assert data["receiver"] == 8 and len(rows) == len(data["menus"]) == 75
    assert {row["menu"] for row in rows} == set(range(75))
    pairs = {}
    early_versions = {}
    early_tickets = {}
    for row in rows:
        prior = data["priorJournals"][row["prior"]]
        assert [event["version"] for event in prior] == list(range(194))
        early, = (
            event for event in prior
            if event["kind"] == "credit" and event["clock"]["credit"] == 93
        )
        late = row["first"]
        assert early["owner"] == late["owner"] == ["4", 0]
        physical_payer, side, ordinal = early["contact"]
        assert early["peer"] == physical_payer
        home, lane = physical_payer
        early_tickets[row["menu"]] = (2 * int(home) + lane, side, ordinal)
        assert row["payment"] == [25, 2, 28] and late["contact"] == [["12", 1], 2, 28]
        assert late["kind"] == "credit" and late["clock"]["credit"] == 96
        assert late["version"] == 194 and late["previous"] == prior[-1]["version"]
        if early["version"] == 187:
            assert prior[188]["kind"] == "debit" and prior[188]["clock"]["credit"] == 93
            assert MARK not in prior[188]
        else:
            assert early["version"] == 188
        early_versions[row["menu"]] = early["version"]
        pairs[row["menu"]] = (early[MARK], late[MARK])

    assert {menu for menu, version in early_versions.items() if version == 187} == {25, 60}
    assert Counter(early_tickets.values()) == {(25, 2, 27): 51, (5, 2, 34): 24}
    assert all(early_tickets[menu] == (25, 2, 27) for menu in (0, 1, 30, 31))
    assert Counter(pairs.values()) == {
        (90, 93): 8, (90, 94): 8, (90, 95): 10,
        (92, 93): 6, (92, 94): 24, (92, 95): 6,
        (93, 93): 10, (93, 95): 3,
    }
    return pairs


def check():
    pairs = read_pairs()
    atoms = set(pairs.values())
    late_events = list(subsets(atoms))
    # Sets of enrolled histories give exact coefficients for arbitrary trial weights.
    for early_event in subsets({first for first, _ in atoms}):
        retained = {menu for menu, (first, _) in pairs.items() if first in early_event}
        for late_event in late_events:
            observed = {menu for menu in retained if pairs[menu] in late_event}
            intersection = {pair for pair in late_event if pair[0] in early_event}
            assert observed == {menu for menu, pair in pairs.items() if pair in intersection}

    ensembles = [[pairs[menu] for menu in group] for group in ((0, 31), (1, 30))]
    a, b = ensembles
    assert a == [(93, 95), (92, 93)] and b == [(93, 93), (92, 95)]
    assert all(Counter(pair[i] for pair in a) == Counter(pair[i] for pair in b)
               for i in (0, 1))
    assert {pair[1] for pair in a if pair[0] == 93} == {95}
    assert {pair[1] for pair in b if pair[0] == 93} == {93}
    print("75 histories, 8 observed pairs, 8 early predicates, 256 pair predicates;"
          " the two ensembles give 95 versus 93 after the same early mark.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run with assertions enabled.")
    check()
