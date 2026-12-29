"""Decode each paid single-unit flight, retaining local dates and prior credit offsets."""

from argparse import ArgumentParser
from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def origins(sites, old):
    out = {}
    for h, row in sites.items():
        codes = [w & 7 for w in bytes.fromhex(old.get(str(h), ""))]
        out[h] = (
            row["credit"] + sum(k >= 3 for k in codes),
            row["credit"] + row["debit"] + len(codes),
            [row["sent"][k] + codes.count(k) for k in range(3)],
        )
    return out


def flight(source, packet, sites, sink, origin):
    words = {int(h): bytes.fromhex(w) for h, w in packet.items()}
    pages = Counter()
    credits = Counter()
    issued = Counter()
    path = []

    def pop(h):
        tape = words[h]
        idx = pages[h]
        pages[h] += 1
        return tape[idx] & 7, tape[idx] >> 3

    def event(h):
        return [h, origin[h][0] + credits[h], origin[h][1] + pages[h]]

    u = source
    while u != sink:
        k, value = pop(u)
        assert k < 3
        v = sites[u]["near"][k]
        issued[u, k] += 1
        t = [u, k, origin[u][2][k] + issued[u, k]]
        payer = event(u)
        if v == sink:
            receiver = None
        else:
            slot, tag = pop(v)
            assert (
                3 <= slot < 6 and sites[v]["priority"][slot - 3] == u and tag == value
            )
            credits[v] += 1
            receiver = event(v)
        path.append(dict(ticket=t, to=v, payer=payer, receiver=receiver, payload=value))
        u = v
    assert all(n == len(words[h]) for h, n in pages.items()) and set(pages) == set(
        words
    )
    return path


def historical_receive(u, v, k, ordinal, old, sites):
    c = sites[v]["credit"]
    page = c + sites[v]["debit"]
    count = sites[u]["sent"][k]
    for b in bytes.fromhex(old.get(str(v), "")):
        page += 1
        slot = b & 7
        if slot < 3:
            continue
        c += 1
        if sites[v]["priority"][slot - 3] == u:
            count += 1
            if count == ordinal:
                return [v, c, page]
    return None


def returns(source, path):
    first = path[0]
    assert first["payer"][0] == source
    hits = [e for e in path if e["to"] == source]
    adjacent = sum(e["payer"][0] == n["to"] for e, n in zip(path, path[1:]))
    firstReturn = None if not hits else hits[0]["receiver"][1] - first["payer"][1]
    return dict(
        firstReturn=firstReturn,
        callerReceipts=len(hits),
        immediateBilateralReturns=adjacent,
        paidIssues=len(path),
        homesVisited=len(set(e["payer"][0] for e in path)),
    )


def bilateral(path):
    """Pair consecutive contacts on one door when their directions reverse."""
    previous = {}
    answered = {}
    for e in path:
        u = e["payer"][0]
        v = e["to"]
        if e["receiver"] is None:
            continue
        edge = tuple(sorted((u, v)))
        before = previous.get(edge)
        if before is not None and before["payer"][0] == v and before["to"] == u:
            key = (tuple(before["ticket"]), tuple(e["ticket"]))
            answered[key] = (
                e["receiver"][1] - before["payer"][1],
                e["payer"][1] - before["receiver"][1],
            )
        previous[edge] = e
    return answered


def verify(cut):
    old = load(cut / "books-202-1500.json.gz")
    fresh = load(HERE / "books.json.gz")
    sites = {int(h): s for h, s in old["sites"].items()}
    prior = [old["modes"]["location"]["runs"][str(m)]["words"] for m in (2, 3)]
    starts = [origins(sites, p) for p in prior]
    menu = fresh["launches"]
    assert menu == sorted(set(menu)) and len(menu) == 70 and len(fresh["annulus"]) == 35
    rows = {}
    results = {}
    coupled = []
    same_routes = []
    addresses = []
    total_shared = 0
    for h in menu:
        raw = [fresh["arms"][str(mask)][str(h)] for mask in (2, 3)]
        x, y = paths = [
            flight(h, raw[i], sites, old["sink"], starts[i]) for i in range(2)
        ]
        measures = [returns(h, q) for q in paths]
        e0, e1 = map(bilateral, paths)
        shared = set(e0) & set(e1)
        assert all(e0[k] == e1[k] for k in shared)
        total_shared += len(shared)
        same = raw[0] == raw[1]
        absolute = x == y
        assert same == absolute
        if same:
            same_routes.append(h)
            assert measures[0] == measures[1] and all(
                r["payer"][0] not in (0, 3) for r in x
            )
        if any({e["payer"][0], e["to"]} == {37, 56} for e in x):
            coupled.append(h)
        if any(e["to"] == 37 or e["payer"][0] == 37 for e in x) or any(
            e["to"] == 56 or e["payer"][0] == 56 for e in x
        ):
            addresses.append(h)
        rows[h] = dict(
            samePaidBooks=same,
            sameAbsoluteTicketsAndDates=absolute,
            byMask=dict(zip((2, 3), measures)),
            sharedRequestAndReplyTickets=len(shared),
            answerPairsOnlyInMask2=len(set(e0) - set(e1)),
            answerPairsOnlyInMask3=len(set(e1) - set(e0)),
        )
        if h == 21:
            assert (
                [a["payer"][0] for a in x[:4]]
                == [21, 8, 3, 0]
                == [a["payer"][0] for a in y[:4]]
            )
            lowRequest, highRequest = x[2], y[2]
            assert (
                lowRequest["ticket"] == highRequest["ticket"]
                and lowRequest["to"] == highRequest["to"] == 0
            )
            assert (
                x[3]["to"] == 5
                and y[3]["to"] == 3
                and not any(e["payer"][0] == 0 and e["to"] == 3 for e in x)
            )
            reply = y[3]
            u, k, n = reply["ticket"]
            oldReply = historical_receive(u, 3, k, n, prior[0], sites)
            assert (
                oldReply
                and oldReply[2] < lowRequest["payer"][2]
                and highRequest["payer"][2] < reply["receiver"][2]
            )
            assert historical_receive(u, 3, k, n, prior[1], sites) is None
            assert lowRequest["receiver"][1] == highRequest["receiver"][1]
            assert (
                (lowRequest["payer"][1] - starts[0][3][0])
                == (highRequest["payer"][1] - starts[1][3][0])
                == 1
            )
            assert x[0]["payer"][0] not in [e["to"] for e in x + y]
            results = dict(
                firstIssues=[x[:6], y[:6]],
                priorReceiptInMask2=oldReply,
                source3OpeningCredits=[o[3][0] for o in starts],
                sameRequestRelativeCallerCredit=1,
                directReplyDelayAt3=[
                    None,
                    reply["receiver"][1] - highRequest["payer"][1],
                ],
                caller21Receipts=[m["callerReceipts"] for m in measures],
                visitsToHistoricalWitnesses=[
                    sum(e["payer"][0] in (37, 56) for e in t) for t in paths
                ],
            )
    assert set(menu) - set(same_routes) == {21} and set(fresh["annulus"]) <= set(
        same_routes
    )
    assert total_shared == 8582 and rows[21]["sharedRequestAndReplyTickets"] == 0
    assert coupled == [20, 37, 39, 56, 58, 60]
    assert all(
        r["byMask"][2]["firstReturn"] == r["byMask"][3]["firstReturn"]
        and r["byMask"][2]["firstReturn"] in (1, None)
        and r["byMask"][2]["callerReceipts"] == r["byMask"][3]["callerReceipts"]
        for r in rows.values()
    )
    return dict(
        launches=len(menu),
        annulus=fresh["annulus"],
        sameAbsoluteCount=len(same_routes),
        sharedBilateralAnswers=total_shared,
        samePaidBooksCount=len(same_routes),
        shotsThroughHistoricalDoor=coupled,
        shotsTouching37or56=addresses,
        callerFirstReturnCount=sum(
            r["byMask"][2]["firstReturn"] is not None for r in rows.values()
        ),
        callerReceiptsMatch=all(
            r["byMask"][2]["callerReceipts"] == r["byMask"][3]["callerReceipts"]
            for r in rows.values()
        ),
        positive=results,
        byLaunch=rows,
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--cut", type=Path)
    cli.add_argument("--record", action="store_true")
    a = cli.parse_args()
    if not __debug__:
        cli.error("Run with assertions.")
    cut = a.cut or next(p for p in HERE.parents if p.name == "cut_variance")
    s = json.dumps(verify(cut.resolve()), indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if a.record:
        path.write_text(s)
    assert path.read_text() == s
    print("Verified 70 pairs of fresh absolute and relative payment histories.")
