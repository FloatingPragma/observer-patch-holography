"""Check the additional paid route on the bounded Level 202 grant-15 books."""

import argparse
from collections import Counter
from hashlib import sha256
from itertools import pairwise
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from read import all_attributions, book_order, data

TRIALS = HERE.parent / "flight_detection"
TURN = HERE.parent / "matter_clock" / "turn-books.json.gz"
FLIGHT = TRIALS / "books.json.gz"
CONTROL = (72, 2, 581)


def assignments(arm, order, stamps, sink):
    """Apply the common assignment checker while keeping a delayed unit unavailable."""
    local = arm["local"]
    grants = [49] + ([] if arm["reference"] is None else [arm["reference"]])
    grant_sites = grants.copy()
    pulse = arm["pulse"]
    if pulse:
        # The last label is in escrow until this measured local boundary.
        # The following two auxiliary operations change only its eligibility.
        # No auxiliary ticket enters the recorded order, clock or route below.
        reserve = -1
        local = {**local, str(reserve): {"near": [pulse["home"]]}}
        grants.append(reserve)
        grant_sites.append(pulse["home"])
        cut = (pulse["home"], pulse["afterEntry"], pulse["credit"])
        i = next(i for i, e in enumerate(order) if stamps[e] == cut)
        assert not order[i][3]
        order = [
            *order[: i + 1],
            (reserve, 0, 1, 0),
            (reserve, 0, 1, 1),
            *order[i + 1 :],
        ]
    return grant_sites, all_attributions(local, order, grants, sink)


def compare(source, target, arms, sink):
    base, joint = arms[source], arms[target]
    one, both = base["local"], joint["local"]
    for u in one:
        assert {k: v for k, v in one[u].items() if k != "words"} == {
            k: v for k, v in both[u].items() if k != "words"
        }
    old, _ = book_order(one, sink)
    order, stamps = book_order(both, sink)
    # Build the filter from the baseline alone: the per-side final paid ordinal.
    ceilings = {}
    for name, b in one.items():
        counts = Counter(w & 7 for w in bytes.fromhex(b["words"]))
        ceilings.update(
            {(int(name), k): m + counts[k] for k, m in enumerate(b["sent"])}
        )

    def in_excess(e):
        u, k, n, _ = e
        return n > ceilings.get((u, k), both[str(u)]["sent"][k])

    new = [e for e in order if in_excess(e)]
    assert set(old) == {e for e in order if not in_excess(e)}
    assert new and not new[0][3] and not new[-1][3]
    added = 72 if joint["pulse"] is None else joint["pulse"]["home"]
    assert new[0][0] == added and both[str(new[-1][0])]["near"][new[-1][1]] == sink
    for a, b in pairwise(new):
        assert b[3] != a[3]
        if b[3]:
            assert a[:3] == b[:3]
        else:
            assert stamps[a][0] == stamps[b][0] and stamps[a][1] < stamps[b][1]
    if joint["pulse"]:
        assert stamps[new[0]][1] > joint["pulse"]["afterEntry"]
    grants, states = assignments(joint, order, stamps, sink)
    old_ends = {e[:3] for e in old if not e[3] and one[str(e[0])]["near"][e[1]] == sink}
    end = new[-1][:3]
    assert end not in old_ends and all(set(s) == old_ends | {end} for s in states)
    terminal_options = [sorted({s[k] for s in states}) for k in range(len(grants))]
    counts = Counter()
    # Where desired, detect empty paid holdings under a nonzero virtual surplus.
    cash = Counter([49] + ([] if joint["reference"] is None else [joint["reference"]]))
    active = Counter([] if joint["pulse"] else [added])
    examples = []
    extra = set(new)
    for e in order:
        u, entry, credit = stamps[e]
        change = 1 if e[3] else -1
        cash[u] += change
        active[u] += change * int(e in extra)
        assert cash[u] >= 0 and active[u] in (0, 1)
        if active[u] and not cash[u]:
            counts["unoccupiedWaits"] += 1
            if not examples:
                examples.append([u, entry, credit, *e])
        if joint["pulse"] and (u, entry) == (added, joint["pulse"]["afterEntry"]):
            cash[u] += 1
            active[u] += 1
    assert not any(active.values()) and not any(cash.values())
    legs = [e[:3] for e in new if not e[3]]
    sample = [(e[:3], stamps[e][1:]) for e in (new[0], new[-1])]
    return dict(
        reference=source,
        joint=target,
        addedAt=added,
        pulse=joint["pulse"],
        baselineTransfers=(len(old) + len(old_ends)) // 2,
        jointTransfers=len(legs) + (len(old) + len(old_ends)) // 2,
        causalExcessTransfers=len(legs),
        orderedTicketSHA256=sha256(
            json.dumps(legs, separators=(",", ":")).encode()
        ).hexdigest(),
        start=sample[0],
        end=sample[-1],
        baselineTerminalTickets=sorted(old_ends),
        actualGrantSites=grants,
        possibleTerminalTicketsByGrant=terminal_options,
        actualNewExitOwnerSites=sorted(
            {grants[k] for s in states for k, t in enumerate(s) if t == end}
        ),
        jointAssignments=len(states),
        emptyWaitCuts=counts["unoccupiedWaits"],
        firstEmptyWait=examples,
    )


def run():
    d, turn = data(FLIGHT), data(TURN)
    assert d["turnSHA256"] == sha256(TURN.read_bytes()).hexdigest()
    assert (tuple(d["trigger"]), d["cold"], d["sink"]) == (
        CONTROL,
        turn["root"],
        turn["sink"],
    )
    arms = d["arms"]
    assert (
        arms["original-shut"]["local"] == turn["withheld"]
        and arms["reference-shut"]["local"] == turn["localGrant"]
    )
    cases = [("original-shut", "reference-shut")]
    for ref in ("original", "reference"):
        cases.extend((f"{ref}-shut", f"{ref}-{u}") for u in (51, 103))
    reports = [compare(a, b, arms, d["sink"]) for a, b in cases]
    assert [
        (
            r["causalExcessTransfers"],
            r["actualNewExitOwnerSites"],
            r["jointAssignments"],
        )
        for r in reports
    ] == [
        (1554, [49], 1),
        (1551, [51], 1),
        (1573, [49], 1),
        (142, [51, 72], 2),
        (124, [72], 2),
    ]
    assert [r["end"][0] for r in reports] == [(2683, 0, 151)] * 3 + [(330, 2, 238)] * 2
    assert reports[0]["start"] == ((72, 2, 582), (3488, 1742))
    assert reports[0]["possibleTerminalTicketsByGrant"] == [
        [(2683, 0, 151)],
        [(6316, 0, 38)],
    ]
    return dict(
        sourceSHA256=sha256(FLIGHT.read_bytes()).hexdigest(),
        turnSHA256=d["turnSHA256"],
        comparisons=reports,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Verification requires assertions")
    value = run()
    raw = json.dumps(value, indent=2) + "\n"
    dst = HERE / "flight.json"
    if args.record:
        dst.write_text(raw)
    assert raw == dst.read_text()
    for r in value["comparisons"]:
        print(
            r["joint"],
            r["causalExcessTransfers"],
            r["end"],
            r["actualNewExitOwnerSites"],
            r["emptyWaitCuts"],
        )
