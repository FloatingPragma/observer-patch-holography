"""Verify the paid paths enclosing a receiver's observation while 24 can spend the surplus."""

import gzip
import json
from collections import deque, defaultdict
from pathlib import Path
from argparse import ArgumentParser

HERE = Path(__file__).resolve().parent


def graph(case):
    origins, words = case["origins"], case["words"]
    links = defaultdict(list)
    tickets = {}
    incoming = []
    notes = {}
    at = defaultdict(list)
    for s, tape in words.items():
        h = int(s)
        o = origins[s]
        page, credit = o["page"], o["credit"]
        sent = o["sent"][:]
        ins = {}
        for j, b in enumerate(bytes.fromhex(tape), page + 1):
            node = (h, j)
            at[h].append(node)
            if j > page + 1:
                links[h, j - 1].append(node)
            code = b & 7
            if code < 3:
                peer = o["near"][code]
                sent[code] += 1
                ticket = (h, code, sent[code])
                tickets[ticket] = (node, peer, b >> 3)
            else:
                assert code < 6
                credit += 1
                peer = o["priority"][code - 3]
                po = origins[str(peer)]
                k = po["near"].index(h)
                ins[peer] = ins.get(peer, po["sent"][k]) + 1
                ticket = (peer, k, ins[peer])
                incoming.append((ticket, node, b >> 3))
            notes[node] = (peer, code < 3, credit, ticket, b >> 3)
    for t, n, tag in incoming:
        issuer, v, issued = tickets[t]
        assert v == n[0] and issued == tag
        links[issuer].append(n)
    return links, notes, at


def parents(graph, start):
    q = deque([start])
    prev = {start: None}
    while q:
        n = q.popleft()
        for x in graph[n]:
            if x not in prev:
                prev[x] = n
                q.append(x)
    return prev


def path(prev, start, end, notes):
    assert end in prev
    out = []
    v = end
    while v != start:
        u = prev[v]
        if u[0] != v[0]:
            peer, send, credit, ticket, tag = notes[u]
            assert send and peer == v[0] and notes[v][3:] == (ticket, tag)
            out.append(
                dict(
                    ticket=ticket,
                    payload=tag,
                    sourcePage=u[1],
                    destinationPage=v[1],
                    receiver=v[0],
                    sourceCredit=credit,
                    receiverCredit=notes[v][2],
                )
            )
        v = u
    return out[::-1]


def rec(n, notes):
    peer, sent, credit, ticket, tag = notes[n]
    return dict(
        home=n[0],
        page=n[1],
        credit=credit,
        peer=peer,
        outgoing=sent,
        ticket=ticket,
        payload=tag,
    )


def price(words):
    issues = bytes.fromhex(words.get("24", ""))
    assert all((w & 7) < 3 for w in issues)
    neighbours = [13, 11, 43]
    for k, p in enumerate(neighbours):
        receipts = bytes.fromhex(words.get(str(p), ""))
        assert all(3 <= (w & 7) < 6 for w in receipts)
        assert [w >> 3 for w in issues if (w & 7) == k] == [w >> 3 for w in receipts]
    return len(issues)


def cut(case):
    net, notes, books = graph(case)
    first24 = next(n for n in books[24] if notes[n][1])
    firstpilot = next(n for n in books[70] if notes[n][:2] == (97, False))
    sourceReach = parents(net, first24)
    last = books[24][-1]
    rev = defaultdict(list)
    for n, children in list(net.items()):
        for k in children:
            rev[k].append(n)
    canReturn = parents(rev, last)
    eligible = [
        n
        for n in books[70]
        if n in sourceReach
        and n in canReturn
        and n[1] >= firstpilot[1]
        and not notes[n][1]
    ]
    assert eligible
    witness = next((n for n in eligible if notes[n][0] == 97), eligible[0])
    reachable = parents(net, witness)
    back = next(n for n in books[24] if n in reachable and not notes[n][1])
    return dict(
        firstPilotReceipt=rec(firstpilot, notes),
        openingIssue=rec(first24, notes),
        witness=rec(witness, notes),
        closingReceipt=rec(back, notes),
        outward=path(sourceReach, first24, witness, notes),
        returning=path(reachable, witness, back, notes),
    )


def verify():
    with gzip.open(HERE / "books.json.gz", "rt") as f:
        arch = json.load(f)
    out = {}
    for m, a in arch.items():
        result = {}
        for p in (0, 1):
            k = f"0/{p}"
            s = f"1/{p}"
            lower = a["cases"][k]
            higher = a["cases"][s]
            c = cut(lower)
            d = a[f"firstDifference/{p}"]
            pair = list(map(price, d["lastMatchedPrice"]))
            assert 0 <= pair[0] < 3 and pair[1] == pair[0] + 1
            assert price(lower["beforePrice"]) == price(lower["afterPrice"]) == 473
            assert price(higher["beforePrice"]) == price(higher["afterPrice"]) == 474
            v = d["peer"]
            door = d["door"]
            slot = d["slot"]
            windows = d["windows"]
            paybooks = [bytes.fromhex(b["24"]) for b in windows]
            assert paybooks[1][:-1] == paybooks[0] and (paybooks[1][-1] & 7) == door
            ins = [bytes.fromhex(b[str(v)]) for b in windows]
            r = next(i for i, w in enumerate(ins[1]) if (w & 7) == 3 + slot)
            assert (
                ins[1][:r] + ins[1][r + 1 :] == ins[0]
                and ins[1][r] >> 3 == paybooks[1][-1] >> 3
            )
            c["firstExtra"] = dict(
                pricesBefore=pair,
                from24=[24, door, d["ordinal"]],
                senderCredit=d["endCredits"][0],
                peer=v,
                receiverCredit=d["before"][str(v)][0] + r + 1,
                otherCommonReceipts=len(ins[0]),
            )
            result[p] = c
        assert (
            result[0]["firstPilotReceipt"]["ticket"]
            == result[1]["firstPilotReceipt"]["ticket"]
        )
        assert (
            result[0]["firstPilotReceipt"]["credit"]
            != result[1]["firstPilotReceipt"]["credit"]
        )
        for pilot, row in result.items():
            assert row["firstPilotReceipt"]["ticket"] == (97, 0, 610)
            assert row["firstPilotReceipt"]["credit"] == (1796 if pilot else 1797)
            assert [
                row[key]["credit"]
                for key in ("openingIssue", "witness", "closingReceipt")
            ] == [2385, 1803, 2399]
            assert row["witness"]["ticket"] == (97, 0, 612)
            assert row["firstExtra"] == dict(
                pricesBefore=[2, 3],
                from24=[24, 1, 6537],
                senderCredit=18243,
                peer=11,
                receiverCredit=19012,
                otherCommonReceipts=2,
            )
        out[m] = result
    return out


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    a = p.parse_args()
    if not __debug__:
        p.error("Run with assertions.")
    s = json.dumps(verify(), sort_keys=True, indent=2) + "\n"
    dest = HERE / "readings.json"
    if a.record:
        dest.write_text(s)
    assert dest.read_text() == s
    print("Verified the observer paths, separate prices and first source contact.")
