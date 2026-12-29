"""Decode each nominated request and reverse return from both local contact books."""

from argparse import ArgumentParser
from collections import deque
from fractions import Fraction
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
ANN = HERE.parents[3]


def load(p):
    return json.loads(gzip.decompress(p.read_bytes()))


def rays(sites):
    distance = {0: 0}
    pending = deque([0])
    while pending:
        h = pending.popleft()
        if distance[h] >= 5:
            continue
        for v in sites[h]["near"]:
            if v in sites and v not in distance:
                distance[v] = distance[h] + 1
                pending.append(v)

    def extend(path):
        if len(path) == 6:
            return [path]
        return [
            q
            for v in sites[path[-1]]["near"]
            if distance.get(v) == len(path)
            for q in extend([*path, v])
        ]

    return [min(extend([0, first])) for first in sites[0]["near"]]


def unpack(raw, initial, sites):
    books = {}
    sent = {}
    receipts = {}
    for name, blob in raw.items():
        h = int(name)
        clock = initial[name]["credit"]
        ordinal = initial[name]["counts"].copy()
        page = sum(ordinal)
        book = []
        for w in bytes.fromhex(blob):
            op = w & 7
            page += 1
            ordinal[op] += 1
            if op < 3:
                payer = h
                payee = sites[h]["near"][op]
                port = op
                kind = "out"
            else:
                payer = sites[h]["priority"][op - 3]
                payee = h
                port = sites[payer]["near"].index(h)
                kind = "in"
                clock += 1
            ident = (payer, port, ordinal[op])
            event = dict(
                ticket=ident,
                payer=payer,
                payee=payee,
                payload=w >> 3,
                page=page,
                credit=clock,
                kind=kind,
            )
            m = sent if kind == "out" else receipts
            assert ident not in m
            m[ident] = event
            book.append(event)
        books[h] = book
    assert sent.keys() == receipts.keys()
    assert all(sent[k]["payload"] == receipts[k]["payload"] == 31 for k in sent)
    return books, receipts


def window(sites, path, ticker, initial, source, mode):
    books, receipts = unpack(source["words"], initial, sites)
    whole = path + path[-2::-1]
    n = len(path) - 1
    held = mode == "stopped"
    events = []
    side_issues = []
    last_page = 0
    for u, v in zip(whole, whole[1:]):
        out = next(
            (
                s
                for s in books[u]
                if s["kind"] == "out" and s["payee"] == v and s["page"] > last_page
            ),
            None,
        )
        if out is None:
            assert held and len(events) == n and u == path[-1]
            break
        got = receipts[out["ticket"]]
        side_issues.append(
            sum(
                e["kind"] == "out" and last_page < e["page"] < out["page"]
                for e in books[u]
            )
        )
        events.append((out, got))
        last_page = got["page"]
    assert len(events) == (n if held else 2 * n)
    assert [list(s["ticket"]) for s, _ in events] == source["tagged"]
    launch = events[0][0]
    marker = events[n - 1][1]
    witness = dict(
        launch=[launch["page"], launch["credit"]],
        markerAt=[marker["page"], marker["credit"]],
        markerIngressDoor=sites[path[-1]]["near"].index(path[-2]),
        markerReceiptSlot=sites[path[-1]]["priority"].index(path[-2]),
        launchDoor=launch["ticket"][1],
        orderedTickets=[s["ticket"] for s, _ in events],
        beforeTaggedIssue=side_issues,
    )
    # The ordinary neighbour funded as emitter pays through 0 exactly once per full turn.
    tickbook = [s for s in books[0] if s["kind"] == "in" and s["payer"] == ticker]
    assert sum(event["kind"] == "out" for event in books[ticker]) == 3 * len(tickbook)
    if held:
        witness["positiveReturn"] = False
        return witness
    reply = events[n][0]
    arrive = events[-1][1]
    charges = [
        s["payer"]
        for s in books[0]
        if launch["page"] < s["page"] <= arrive["page"] and s["kind"] == "in"
    ]
    elapsed = arrive["credit"] - launch["credit"]
    ticks = charges.count(ticker)
    strays = elapsed - ticks - 1
    # Each extra one-issue attempt after the actual launch costs another
    # eligible visit and exactly one independent paid marker at 0. A faster
    # turn reaches its nominated door during that same visit.
    assert ticks == n + (sum(side_issues[1:]) if mode == "paced" else 0)
    assert elapsed == len(charges) and charges[-1] == path[1]
    assert set(charges) <= {ticker, path[1]} and strays in (0, 1)
    assert reply["ticket"][1] == witness["markerIngressDoor"]
    assert reply["credit"] == marker["credit"]
    witness.update(
        positiveReturn=True,
        returnAt=[arrive["page"], arrive["credit"]],
        span=elapsed,
        ticks=ticks,
        strays=strays,
        markerReplyAt=[reply["page"], reply["credit"]],
        markerEgressDoor=reply["ticket"][1],
        receiverWait=reply["credit"] - marker["credit"],
        returnDoor=sites[0]["near"].index(path[1]),
        returnReceiptSlot=sites[0]["priority"].index(path[1]),
    )
    return witness


def run():
    geo = load(ANN.parents[1] / "books-202-1500.json.gz")
    sites = {int(h): s for h, s in geo["sites"].items()}
    paths = rays(sites)
    book = load(HERE / "books.json.gz")
    results = {}
    table = {}
    assert set(book) == {f"{m}/{d}" for m in range(8) for d in (0, 3)}
    for label, arm in book.items():
        rows = {}
        for i, ray in enumerate(paths):
            ticker = sites[0]["near"][(i + 1) % 3]
            for depth in (3, 4, 5):
                tests = {}
                for mode in ("paced", "fast", "stopped"):
                    k = f"{i}/{depth}/{mode}"
                    tests[mode] = window(
                        sites,
                        ray[: depth + 1],
                        ticker,
                        arm["starts"],
                        arm["cases"][k],
                        mode,
                    )
                    rows[k] = tests[mode]
                assert (
                    tests["paced"]["orderedTickets"] == tests["fast"]["orderedTickets"]
                )
                for field in ("launch", "markerAt"):
                    assert tests["paced"][field] == tests["stopped"][field]
                assert (
                    tests["paced"]["orderedTickets"][:depth]
                    == tests["stopped"]["orderedTickets"]
                )
                # Interest lies in work on signal legs, independently of how often
                # the ticker acted. Both drives made the same directed signal issues.
                paid = []
                for mode in ("paced", "fast"):
                    raw = arm["cases"][f"{i}/{depth}/{mode}"]["words"]
                    paid.append(
                        {
                            h: [
                                w
                                for w in bytes.fromhex(raw.get(str(h), ""))
                                if w & 7 < 3
                            ]
                            for h in ray[: depth + 1]
                        }
                    )
                assert paid[0] == paid[1]
        results[label] = rows
        table[label] = {}
        for mode in ("paced", "fast"):
            cells = {}
            for a, b in ((3, 4), (4, 5)):
                v = {
                    field: sum(
                        Fraction(
                            rows[f"{i}/{b}/{mode}"][field]
                            - rows[f"{i}/{a}/{mode}"][field],
                            3,
                        )
                        for i in range(3)
                    )
                    for field in ("span", "ticks", "strays")
                }
                assert v["span"] == v["ticks"] + v["strays"]
                cells[f"{a}-{b}"] = {field: str(x) for field, x in v.items()}
            table[label][mode] = cells
    contrasts = {}
    for mode in ("paced", "fast"):
        comparisons = {}
        for j, k in ((2, 1), (5, 3), (3, 6), (2, 4)):
            comparisons[f"{j}-{k}"] = {
                band: {
                    field: str(
                        Fraction(table[f"{j}/0"][mode][band][field])
                        - Fraction(table[f"{k}/0"][mode][band][field])
                    )
                    for field in ("span", "ticks", "strays")
                }
                for band in ("3-4", "4-5")
            }
        contrasts[mode] = comparisons
    return dict(rays=paths, windows=results, armMeans=table, donor0Contrasts=contrasts)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    o = p.parse_args()
    if not __debug__:
        p.error("Enable assertions.")
    data = run()
    raw = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    dest = HERE / "readings.json.gz"
    if o.record:
        dest.write_bytes(gzip.compress(raw, mtime=0))
    assert gzip.decompress(dest.read_bytes()) == raw
    print(data["rays"])
    print(data["donor0Contrasts"])
