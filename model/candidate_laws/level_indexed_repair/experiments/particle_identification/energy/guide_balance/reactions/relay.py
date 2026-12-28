"""Read two actual relay tickets, their causal order, and three passive marker controls."""

import argparse
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path


HERE = Path(__file__).resolve().parent
# Original ring payers and receivers, not experiment-specific decoder inputs.
RELAYS = {(0, 2): (0, 1833, 2), (0, 4): (4, 2025, 0), (2, 4): (2, 1873, 4)}


def tape_graph(pages, chart):
    parents, issue, receipt, credits = {}, {}, {}, {}
    sent, received = Counter(), Counter()
    for key, raw in pages.items():
        u = int(key)
        credit = 0
        for entry, word in enumerate(bytes.fromhex(raw), 1):
            k, bit = word % 8, word // 8
            assert k < 6
            e = (u, entry)
            parents[e] = [] if entry == 1 else [(u, entry - 1)]
            if k < 3:
                v = chart[key][0][k]
                sent[u, v] += 1
                issue[u, v, sent[u, v]] = (e, bit)
            else:
                v = chart[key][1][k - 3]
                credit += 1
                received[v, u] += 1
                receipt[v, u, received[v, u]] = (e, bit)
            credits[e] = credit
    assert issue.keys() == receipt.keys()
    for ticket, (end, mask) in receipt.items():
        begin, other = issue[ticket]
        assert other == mask
        parents[end].append(begin)
    return parents, issue, receipt, credits


def past(parents, event):
    pending = list(parents[event])
    found = set()
    while pending:
        e = pending.pop()
        if e not in found:
            found.add(e)
            pending.extend(parents[e])
    return found


def strip(raw):
    return bytes(v % 8 for v in bytes.fromhex(raw)).hex()


def run():
    with gzip.open(HERE.parent / "books.json.gz") as stream:
        guides = json.load(stream)
    with gzip.open(HERE / "relay-books.json.gz") as stream:
        marked = json.load(stream)
    chart = json.loads((HERE.parent / "aperture.json").read_bytes())
    ports = guides["short"]["ports"]
    forks = {int(i): p["ring"] for i, p in ports.items()}
    templates = {
        i: guides["short"]["cases"][f"solo/{i}/0"]["pages"][str(f)]
        for i, f in forks.items()
    }
    for i, raw in templates.items():
        assert chart[str(forks[i])][1][int(raw[:2], 16) - 3] == ports[str(i)]["gate"]
    before_first, at_credit, counts, signed = Counter(), Counter(), Counter(), Counter()
    miswired = 0
    for setting, guide in guides.items():
        for name, row in guide["cases"].items():
            receiver = guide["receiver"]
            pairname = name.split("/")[0]
            enrolled = tuple(map(int, pairname.split(","))) if "," in pairname else None
            expected = {
                i: row["pages"].get(str(site)) == templates[i]
                for i, site in forks.items()
            }
            for placement, bits in marked["gateBits"].items():
                flags = dict(zip((0, 2, 4), bits))
                pages = marked["cases"][setting][placement][name]
                assert {u: strip(raw) for u, raw in pages.items()} == row["pages"]
                parents, issue, intake, credits = tape_graph(pages, chart)
                for pair, (i, bridge, j) in RELAYS.items():
                    u, v = forks[i], forks[j]
                    assert set(chart[str(u)][0]) & set(chart[str(v)][0]) == {bridge}
                    first = {
                        k: strip(pages.get(str(forks[k]), ""))[:2] == templates[k][:2]
                        for k in (i, j)
                    }
                    assert all(first[k] == expected[k] for k in (i, j))
                    # Input to the actual decoder: v's own first payer, then its
                    # own received words on the specified side from the bridge.
                    words = bytes.fromhex(pages.get(str(v), ""))
                    bridge_slot = 3 + chart[str(v)][1].index(bridge)
                    reports = [word // 8 for word in words if word % 8 == bridge_slot]
                    truth = expected[i] and expected[j]
                    decoded = first[j] and any(mask & flags[i] for mask in reports)
                    assert decoded == (truth and placement != "blank")
                    counts[placement] += 1
                    signed[placement] += bool(decoded)
                    if placement == "rotated":
                        old_flag = marked["gateBits"]["gates"][i // 2]
                        miswired += (
                            first[j] and any(mask & old_flag for mask in reports)
                        ) != truth
                    if pair != enrolled:
                        continue
                    assert len(reports) == 1
                    # Matched on the actual enrolled pair, both positive and negative
                    # results have a real arriving ticket. A blank is no clock reading.
                    upstream, down = (u, bridge, 1), (bridge, v, 1)
                    s0 = issue[upstream][0]
                    b0, b1 = intake[upstream][0], issue[down][0]
                    event = intake[down][0]
                    assert (u, 1) in past(parents, s0)
                    assert (
                        s0 in parents[b0] and b0 in parents[b1] and b1 in parents[event]
                    )
                    assert (v, 1) == event or (v, 1) in past(parents, event)
                    assert event in past(parents, (receiver, 2))
                    if placement != "blank":
                        assert bool(reports[0] & flags[i]) == first[i]
                    if placement == "gates":
                        mode = name.split("/")[-1]
                        at_credit[mode, credits[event]] += 1
                        if event in past(parents, (receiver, 1)):
                            before_first[mode, "before"] += 1
                        else:
                            assert (receiver, 1) not in past(parents, event)
                            before_first[mode, "incomparable"] += 1
    assert all(counts[k] == 258 for k in ("blank", "gates", "rotated"))
    assert signed == Counter(gates=24, rotated=24)
    assert at_credit == Counter(
        {("joint", 2): 24, ("ij", 1): 16, ("ij", 2): 8, ("ji", 1): 8, ("ji", 2): 16}
    )
    assert before_first == Counter(
        {
            ("joint", "before"): 16,
            ("joint", "incomparable"): 8,
            ("ij", "before"): 24,
            ("ji", "before"): 24,
        }
    )
    assert miswired > 0
    example = {}
    for order, label in (("joint", "joint"), ("ji", "1835First")):
        name = f"0,2/00/{order}"
        bare = guides["short"]["cases"][name]["pages"]
        actual = marked["cases"]["short"]["gates"][name]
        _, _, intake, credits = tape_graph(actual, chart)
        date, mask = intake[1833, 1896, 1]
        assert bare["1896"] == "03000501" and bare["1841"] == "0304"
        assert credits[date] == 2 and mask == (1 if order == "joint" else 2)
        example[label] = dict(
            payer=1833,
            receiver=1896,
            credit=credits[date],
            ordinal=1,
            payload=mask,
            bareAt1896=bare["1896"],
            bareAt1841=bare["1841"],
        )
    return dict(
        settings=86,
        placements=3,
        forkPairScoresPerPlacement=258,
        affirmativeReads=dict(signed),
        wrongWithUnchangedDecoderAfterRotation=miswired,
        enrolledPairsWithAnActualBridgeReceipt=72,
        allBeforeSecondReceiptAt1841=True,
        jointAtDownstreamCredit2=24,
        serialAtDownstreamCredits1and2=[24, 24],
        jointBeforeFirstReceiptAt1841=16,
        jointIncomparableWithFirstReceiptAt1841=8,
        serialBeforeFirstReceiptAt1841=48,
        shortGuideDonors2027and1835=example,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    report = run()
    encoded = json.dumps(report, indent=2) + "\n"
    path = HERE / "relay-readings.json"
    if args.record:
        path.write_text(encoded)
    assert path.read_text() == encoded
    print(encoded)
