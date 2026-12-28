"""Replay an internal report one regional entry at a time, then erase its copies."""

import argparse
from collections import defaultdict, deque
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
PULSE = HERE.parents[2]
sys.path.insert(0, str(PULSE))
from read import CUT, MATERIAL, after_source, book, incidence, interval, load  # noqa: E402

PAID = HERE.parents[1] / "volume_matching/paid_cut"
SOURCE = 434
BITS = 24


def project(words, mask):
    return {h: bytes(w & mask for w in v) for h, v in words.items()}


def replay(records, keys, armed, symbol):
    """Use only the ordered regional entries, paired tickets and one internal action."""
    local = defaultdict(list)
    issues = {}
    receipts = {}
    for r in records:
        h, e, _, op, t, _ = r
        if t not in keys:
            continue
        n = (h, e)
        local[h].append(r)
        (issues if op < 3 else receipts)[t] = n
    assert issues.keys() == receipts.keys() == keys
    assert armed["entry"] == armed["trigger"] == 4133
    trigger = (SOURCE, armed["entry"])
    by_id = {(r[0], r[1]): r for row in local.values() for r in row}
    at = by_id[trigger]
    earlier = by_id.get((SOURCE, armed["entry"] - 1))
    assert earlier and earlier[3] >= 3 and earlier[4][0] == 381
    bit = {(371, 2, 688): 8, (434, 2, 690): 16}[at[4]]
    assert bit == armed["code"] and at[2] == armed["credit"]
    degree = {n: 0 for n in by_id}
    forward = defaultdict(list)

    def edge(a, b):
        forward[a].append(b)
        degree[b] += 1

    for row in local.values():
        for a, b in zip(row, row[1:]):
            edge(a[:2], b[:2])
    for t in keys:
        edge(issues[t], receipts[t])
    ready = deque(n for n in by_id if degree[n] == 0)
    count = 0
    stored = defaultdict(int)
    labels = {}
    trace = {}
    first_in = {}
    while ready:
        n = ready.popleft()
        h, e, c, op, t, native = by_id[n]
        if op < 3:
            labels[t] = stored[h]
            if stored[h]:
                trace[t] = None if h == SOURCE else first_in[h]
        else:
            stored[h] |= labels[t]
            if labels[t]:
                first_in.setdefault(h, t)
        assert labels[t] == native == (native & BITS)
        if n == trigger:
            stored[h] |= bit if symbol else 0
        for dst in forward[n]:
            degree[dst] -= 1
            if degree[dst] == 0:
                ready.append(dst)
        count += 1
    assert count == len(by_id) == 2 * len(keys)
    joined = {h: tuple(row) for h, row in local.items()}
    positive = {t: (by_id[issues[t]], by_id[receipts[t]]) for t in trace}
    return (
        joined,
        positive,
        trace,
        dict(
            trigger=at,
            precedingReceipt=earlier,
            rebuiltActions=count,
            positiveTransfers=len(positive),
        ),
    )


def local_paths(positive, trace, ticket):
    route = []
    while True:
        issuance, receipt = positive[ticket]
        route.append(dict(ticket=ticket, payer=issuance[:3], payee=receipt[:3]))
        previous = trace[ticket]
        if previous is None:
            assert issuance[0] == SOURCE and issuance[1] > 4133
            break
        _, incoming = positive[previous]
        assert incoming[0] == issuance[0] and incoming[1] < issuance[1]
        ticket = previous
    return route[::-1]


def run():
    orig = load(CUT / "nested_sources/books-202-1501.json.gz")
    sites = {int(h): row for h, row in orig["sites"].items()}
    science = load(MATERIAL / "paired-1501.json.gz")
    cuts = load(PULSE / "intervals.json.gz")["arms"]
    raws = load(PAID / "signals-first.json.gz")
    result = {}
    classes = defaultdict(dict)
    positives, routes = {}, {}
    members = {}
    for m in (10, 11):
        state = after_source(
            sites, book(orig["modes"]["location"]["runs"][str(m)]["words"])
        )
        source_words = book(science[str(m)]["11+10"])
        frozen = cuts[f"1501/{m}"]["intervals"]["8"]
        keys = {tuple(t) for t in frozen["identifiedTickets"]}
        assert len(keys) == 596
        members[m] = keys
        for mode in ("on", "434"):
            raw = raws[f"{m}/{mode}"]
            w = project(book(raw["words"]), 7 | BITS << 3)
            assert project(w, 7) == project(source_words, 7)
            records, tokens, idx, _, _, _, order = incidence(state, w)
            a, b = [idx[tuple(frozen[k])] for k in ("startTicket", "endTicket")]
            assert order[2] and keys == {tokens[j] for j in interval(a, b, order)}
            local, pos, trace, detail = replay(
                records, keys, raw["armed"][str(SOURCE)], mode == "on"
            )
            classes[mode][m] = local
            result[f"{m}/{mode}"] = detail
            if mode == "on":
                positives[m], routes[m] = pos, trace
            else:
                assert not pos
    assert members[10] == members[11]

    def different(mode):
        a, b = (classes[mode][m] for m in (10, 11))
        return sorted(h for h in set(a) | set(b) if a.get(h, ()) != b.get(h, ()))

    alone = different("434")
    assert alone == [SOURCE]
    common = positives[10].keys() & positives[11].keys()
    excluded = {SOURCE, 26, 144} | {h for pair in orig["sourcePairs"] for h in pair}
    # Require the same payment, both local dates and listener, even before
    # reading its positive code. Sort by recipient and its local entry.
    matched = sorted(
        (positives[10][t][1][0], positives[10][t][1][1], t)
        for t in common
        if all(
            x[:5] == y[:5]
            for x, y in zip(positives[10][t], positives[11][t], strict=True)
        )
        and {t[0], positives[10][t][1][0]}.isdisjoint(excluded)
    )
    pair = None
    for i, (h, _, t) in enumerate(matched):
        for j, _, u in matched[i + 1 :]:
            if len({h, t[0], j, u[0]}) == 4:
                pair = ((h, t), (j, u))
                break
        if pair:
            break
    assert pair, "No disjoint, matched positive receiving tickets in this regional cut"
    paths = {
        m: {h: local_paths(positives[m], routes[m], t) for h, t in pair}
        for m in (10, 11)
    }
    all_recipients = {m: {r[0] for _, r in positives[m].values()} for m in (10, 11)}
    for m in (10, 11):
        assert all(r[5] == {10: 8, 11: 16}[m] for _, r in positives[m].values())
    earliest = {
        m: {
            h: min(r[1:3] for _, r in positives[m].values() if r[0] == h)
            for h in sorted(all_recipients[m])
        }
        for m in (10, 11)
    }
    assert all_recipients[10] & all_recipients[11] <= set(different("on"))
    return dict(
        firstReceived=earliest,
        mechanics={"tickets": 596, "actions": 1192},
        branches=result,
        differingHomesMute=alone,
        differingHomesOn=different("on"),
        positiveAtBoth=len(all_recipients[10] & all_recipients[11]),
        matchedNonSourceTickets=len(matched),
        matchedNonSourceRecipients=len({h for h, _, _ in matched}),
        disjointEndpoints=pair,
        internalPaidPaths=paths,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("enable assertions")
    raw = json.dumps(run(), sort_keys=True, indent=2) + "\n"
    out = HERE / "records.json"
    if args.record:
        out.write_text(raw)
    assert out.read_text() == raw
