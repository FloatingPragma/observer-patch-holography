"""Read 43's two marked credits and audit each genuine issue and receipt on the tree."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE.parent)]
from tree import TOTAL, SEAL, RECEIVER, decode, wiring  # noqa: E402
from cases import cases, reader  # noqa: E402


def check_tickets(start, raw, rig, gates, counts, mode):
    parent, slots, size, order = rig
    words = reader["book"](raw)
    paid, received = defaultdict(bytearray), defaultdict(bytearray)
    # Compare the two streams on each directed contact, in ticket-ordinal order.
    for h, word in words.items():
        s = start[h]
        door = s["hand"]
        for b in word:
            side = b & 7
            if side < 3:
                assert side == door
                door = (door + 1) % 3
                paid[h, s["near"][side]].append(b >> 3)
            else:
                received[s["priority"][side - 3], h].append(b >> 3)
        assert door == s["hand"]
    # One unselected side at the edge can pay the collector, which has no book.
    assert {k: v for k, v in paid.items() if k[1] in start} == received
    for h in order:
        own = SEAL + (0 if mode == "fixed" else counts[h]) if h in gates else 0
        if h == 45 and mode == "missing45":
            own = 0
        children = sum(1 for w in words.get(h, b"") if (w & 7) in slots[h])
        assert len(paid.get((h, parent[h]), ())) == children + own
        outgoing = sum(1 for w in words.get(h, b"") if (w & 7) < 3)
        assert outgoing == 3 * (children + own)
    receiver = words.get(RECEIVER, b"")
    assert all((w & 7) in slots[RECEIVER] for w in receiver)
    return sum(map(len, paid.values())), receiver


def redeem(final_state, row, report_receipts):
    root = final_state[RECEIVER]
    assay = row["work"]
    words = reader["book"](assay["words"])
    paid = words.pop(RECEIVER)
    a, b = assay["versions"]
    assert a == root["credit"] + root["debit"] + report_receipts
    assert b - a == len(paid) == assay["paid"] == 23 + report_receipts
    assert assay["credit"] == root["credit"] + report_receipts
    expected = defaultdict(bytearray)
    for i, entry in enumerate(paid):
        side = (root["hand"] + i) % 3
        assert (entry & 7) == side
        recipient = root["near"][side]
        slot = final_state[recipient]["priority"].index(RECEIVER)
        expected[recipient].append((entry & ~7) + 3 + slot)
    assert words == expected
    return len(paid) - 543


def run():
    reports = reader["load"](HERE / "reports.json.gz")
    marks = reader["load"](HERE.parent / "marks.json.gz")["marks"]
    results = {}
    rooted = {}
    paid_count = Counter()
    lengths = Counter()
    for key, sites, _, catchers, _, start, raw in cases():
        rig = wiring(sites, catchers)
        counts = {
            h: right - left
            for h, (left, right) in zip(catchers, marks[key], strict=True)
        }
        orig = reader["book"](raw["early"])
        for h, n in counts.items():
            assert len(orig.get(h, b"")) == n and all(
                (w & 7) >= 3 for w in orig.get(h, b"")
            )
        desired = sum(counts.values()) - 6
        early_state = reader["after_source"](start, orig)
        final_state = early_state
        for phase in ("probes", "late", "tasks"):
            final_state = reader["after_source"](
                final_state, reader["book"](raw[phase])
            )
        original = reader["book"](raw["probes"])[RECEIVER]
        assert len(original) == 1 and (original[0] & 7) < 3
        node = early_state[RECEIVER]["near"][original[0] & 7]
        for mode, row in reports[key].items():
            communication_start = final_state if mode == "after" else early_state
            paid, root = check_tickets(
                communication_start, row["words"], rig, catchers, counts, mode
            )
            a, b = row["receiverCredits"]
            v, w = row["receiverVersions"]
            assert (
                a == communication_start[RECEIVER]["credit"]
                and a + communication_start[RECEIVER]["debit"] == v
            )
            assert b - a == w - v == len(root)
            reading = decode(b - a, len(catchers))
            added = redeem(final_state, row, len(root))
            stamp, debit, payload = row["probe43"]
            assert payload == original[0]
            if mode == "after":
                assert stamp <= a
            else:
                # No other probe had paid 43 before this issue.
                assert stamp == b and debit + stamp == w + 1
            paid_count[mode] += paid
            lengths[mode] += 1
            if mode == "missing45":
                assert (
                    reading is None
                    and len(root) == 39 * SEAL + sum(counts.values()) - counts[45]
                )
            elif mode == "fixed":
                assert reading == -6 and added == 0
            else:
                assert reading == desired and added == sum(counts.values())
            if mode == "before":
                results[key] = dict(
                    current=reading,
                    firstPayee=node,
                    credits=[a, b],
                    probeCredit=stamp,
                    paidBeyondBaseline=added,
                )
                rooted[key] = root
    assert len(results) == 224 and lengths == dict(
        before=224, after=35, missing45=4, fixed=4
    )
    for key, row in reports.items():
        if "after" in row:
            assert results[key]["current"] == decode(
                row["after"]["receiverCredits"][1] - row["after"]["receiverCredits"][0],
                40,
            )
    controls = {}
    for n, keys in {
        "sameProbeDifferentCurrent": ["1504/4/baseline", "1504/4/coreReversed"],
        "sameCurrentOppositeProbe": ["1500/11/bothReversed", "1505/7/balanced"],
    }.items():
        rows = [results[k] for k in keys]
        controls[n] = dict(
            keys=keys, readings=rows, sameWholeReport=rooted[keys[0]] == rooted[keys[1]]
        )
    assert [
        x["current"] for x in controls["sameProbeDifferentCurrent"]["readings"]
    ] == [0, 2]
    pair = controls["sameCurrentOppositeProbe"]
    assert [x["firstPayee"] for x in pair["readings"]] == [24, 66]
    assert pair["sameWholeReport"] and [x["current"] for x in pair["readings"]] == [
        -1,
        -1,
    ]
    by_seed = {}
    for seed in ("1504", "1500", "1505"):
        choices = [k for k in results if k.startswith(seed + "/")]
        # A lookup from the local report alone cannot distinguish these equal words.
        cells = defaultdict(Counter)
        for k in choices:
            cells[rooted[k]][results[k]["firstPayee"]] += 1
        by_seed[seed] = dict(
            cases=len(choices),
            distinctReports=len(cells),
            forcedNextPayeeErrors=sum(
                sum(v.values()) - max(v.values()) for v in cells.values()
            ),
        )
    sample = results["1504/0/baseline"]
    assert sample["credits"] == [1948, 2474]
    return dict(
        applications=lengths,
        payments=dict(paid_count),
        bySeed=by_seed,
        controls=controls,
        example=sample,
        treeTransmitters=len(rig[3]),
        catcherHops=sum(rig[2].values()),
        reporterGrant=sum(3 * (SEAL * n + TOTAL) for n in rig[2].values()) + 25,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    text = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    dest = HERE / "readings.json"
    if args.record:
        dest.write_text(text)
    assert dest.read_text() == text
    print(text, end="")
