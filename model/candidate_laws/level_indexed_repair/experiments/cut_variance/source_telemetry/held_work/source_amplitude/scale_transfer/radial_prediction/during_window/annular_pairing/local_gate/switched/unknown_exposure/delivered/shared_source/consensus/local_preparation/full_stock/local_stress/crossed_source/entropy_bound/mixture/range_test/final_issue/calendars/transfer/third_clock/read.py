"""Read opposed causal chains for clocks 30 and 45, and test a third map at 103."""

from argparse import ArgumentParser
from fractions import Fraction as Q
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
CHAINS = {
    "10": ((30, 40), (47, 46), (26, 55)),
    "11": ((45, 42), (26, 53), (13, 48), (4, 40), (15, 40)),
}


def receipt_book(tape, info, home):
    credit = info["credit"]
    sent = info["sent"].copy()
    incoming = {int(p): v.copy() for p, v in info["inbound"].items()}
    records = []
    for i, b in enumerate(bytes.fromhex(tape), 1):
        port = b & 7
        if port < 3:
            sent[port] += 1
            peer = info["near"][port]
            kind = "send"
            ticket = (home, port, sent[port])
        else:
            assert port < 6
            peer = info["priority"][port - 3]
            incoming[peer][1] += 1
            credit += 1
            kind = "receive"
            ticket = (peer, *incoming[peer])
        records.append(
            dict(
                index=i,
                credit=credit,
                peer=peer,
                kind=kind,
                ticket=ticket,
                payload=b >> 3,
            )
        )
    return records


def run(base, parent):
    transfer = run_path(str(parent / "read.py"))
    s = run_path(str(base.parent / "flights.py"))["SURVEY"]
    roster = next(c[1] for c in s["cases"]() if c[0] == "1500/11/annulus")
    with gzip.open(base / "range-books.json.gz", "rt") as f:
        archive = json.load(f)
    with gzip.open(HERE / "openings.json.gz", "rt") as f:
        starts = json.load(f)
    books = {}
    for m, row in archive.items():
        logs = row["stages"]["after96"]["ordinary"]["words"]
        books[m] = {
            int(h): receipt_book(logs[h], info, int(h)) for h, info in starts[m].items()
        }

    def at(m, h, t):
        (rec,) = [v for v in books[m][h] if v["kind"] == "receive" and v["credit"] == t]
        return rec

    for h in ("30", "103"):
        assert starts["10"][h] == starts["11"][h]
    # Equal local histories include journal order, directed ticket, grants, local
    # clock and payload. A payer's own additional timing data are checked separately.
    a, b = (books[m][30] for m in ("10", "11"))
    n = min(map(len, (a, b)))
    assert a[:n] == b[:n] and sum(z["kind"] == "receive" for z in a[:n]) == 22
    assert at("10", 30, 1895) == at("11", 30, 1895)
    assert [at(m, 45, 1973)["peer"] for m in ("10", "11")] == [26, 66]
    assert [at(m, 103, 1670)["peer"] for m in ("10", "11")] == [136, 138]

    evidence = {}
    for m, steps in CHAINS.items():
        h0, t0, hn, tn = (30, 1895, 45, 1973) if m == "10" else (45, 1973, 30, 1895)
        prior = at(m, h0, t0)
        home = h0
        chain = []
        for sender, entry in steps:
            assert home == sender
            e = books[m][sender][entry - 1]
            assert e["kind"] == "send" and e["index"] > prior["index"]
            receiver = e["peer"]
            (got,) = [
                v
                for v in books[m][receiver]
                if v["kind"] == "receive"
                and v["ticket"] == e["ticket"]
                and v["payload"] == e["payload"]
            ]
            chain.append(
                dict(
                    fromHome=sender,
                    toHome=receiver,
                    ticket=e["ticket"],
                    payerCredit=e["credit"],
                    recipientCredit=got["credit"],
                    payerProbeEntry=e["index"],
                    recipientProbeEntry=got["index"],
                    payload=e["payload"],
                )
            )
            prior, home = got, receiver
        assert prior == at(m, hn, tn) and home == hn
        evidence[m] = chain
    # Was the same incoming ticket at 30 also paid on the same sender credit?
    remote = {}
    for m in ("10", "11"):
        t = at(m, 30, 1895)
        (pay,) = [
            x
            for x in books[m][t["peer"]]
            if x["kind"] == "send" and x["ticket"] == t["ticket"]
        ]
        remote[m] = dict(
            ticket=t["ticket"],
            payerCredit=pay["credit"],
            recipientCredit=t["credit"],
            payload=t["payload"],
        )

    assert (
        remote["10"]
        == remote["11"]
        == dict(ticket=(15, 2, 667), payerCredit=1957, recipientCredit=1895, payload=31)
    )
    reply_orders = {}
    for m in ("10", "11"):
        request = [e for e in books[m][45] if e["kind"] == "send" and e["peer"] == 66][
            6
        ]
        (trigger,) = [
            e
            for e in books[m][66]
            if e["kind"] == "receive" and e["ticket"] == request["ticket"]
        ]
        accepted = next(
            e
            for e in books[m][66]
            if e["index"] > trigger["index"] and e["kind"] == "send" and e["peer"] == 45
        )
        (returned,) = [
            e
            for e in books[m][45]
            if e["kind"] == "receive" and e["ticket"] == accepted["ticket"]
        ]
        assert request["ticket"] == (45, 0, 659) and accepted["ticket"] == (66, 2, 683)
        assert (
            trigger["credit"] == 1988
            and accepted["credit"] == 1990
            and returned["payload"] == accepted["payload"] == 31
        )
        boundary = at(m, 45, 1973)
        if m == "10":
            assert returned["index"] > boundary["index"] and returned["credit"] == 1974
        else:
            assert returned == boundary
        reply_orders[m] = dict(
            ticket=returned["ticket"],
            senderCredit=accepted["credit"],
            receiverCredit=returned["credit"],
            receiverProbeEntry=returned["index"],
            clock30ReceiptBeforeReturnedTicket=m == "10",
        )
    witness = json.loads((parent / "witness.json").read_bytes())
    edges, order, reference, _, special = transfer["merged"](archive, roster)
    fixed = {
        **reference,
        **{(66, int(t)): Q(v) for t, v in witness["calendar66"].items()},
    }
    grid = (
        31313,
        31361,
        31365,
        31409,
        31413,
        31417,
        31442,
        31490,
        31494,
        31501,
        31549,
        31553,
        31589,
        31593,
        31602,
        31650,
        31654,
        31658,
    )
    chart = {1669 + i: Q(x, 16) for i, x in enumerate(grid)}
    for m in ("10", "11"):
        fixed[m, 103, 0] = chart[1669]
        for v in books[m][103]:
            if v["kind"] == "receive":
                fixed[m, 103, v["index"]] = chart[v["credit"]]
    for story in witness["accounts"].values():
        pins = dict(fixed)
        for m, seq in special.items():
            for u, t in zip(seq, story["timestamps"][m], strict=True):
                assert pins.setdefault(u, Q(t)) == Q(t)
        dates, problem = transfer["extension"](order, edges, pins)
        assert problem is None and dates is not None
        assert all(dates[x] < dates[y] for x, ys in edges.items() for y in ys)
    return dict(
        chains=evidence,
        orderOfTwoMatchedReceipts=reply_orders,
        home30At1895=remote,
        payersAt45Credit1973=[26, 66],
        payersAt103Credit1670=[136, 138],
        matchingNewReceiptsAt30=22,
        clock103={k: str(v) for k, v in chart.items()},
        accounts=sorted(witness["accounts"]),
    )


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--source", type=Path)
    cli.add_argument("--transfer", type=Path, default=HERE.parent)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    datas = (
        json.dumps(
            run(args.source or HERE.parents[3], args.transfer), sort_keys=True, indent=2
        )
        + "\n"
    )
    out = HERE / "readings.json"
    if args.record:
        out.write_text(datas)
    assert out.read_text() == datas
    print(
        "Verified both paid causal chains and both strict calendar extensions with observer 103."
    )
