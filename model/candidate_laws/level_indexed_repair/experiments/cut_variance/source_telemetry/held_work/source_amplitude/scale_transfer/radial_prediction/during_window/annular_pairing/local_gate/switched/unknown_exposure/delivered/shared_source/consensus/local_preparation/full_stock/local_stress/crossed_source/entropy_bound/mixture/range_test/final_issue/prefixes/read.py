"""Identify every measured change in the two round trips along launch 94."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def readings(record, decoder):
    ports = {}
    for h in (45, 66):
        arr = decoder["decode"](record["words"][str(h)], record["origins"][str(h)], h)
        ports[h] = [x for x in arr if x["peer"] == 111 - h]
    calls = list(decoder["pair"](ports[45], ports[66]))
    measured = {}
    for rank in (7, 8):
        value = None
        if len(calls) >= rank:
            req, got = calls[rank - 1]
            response = next(decoder["pair"](ports[66], ports[45], got["page"]), None)
            if response is not None:
                back, returned = response
                value = dict(
                    caller=[req["credit"], returned["credit"]],
                    responder=[got["credit"], back["credit"]],
                    tickets=[req["ticket"], back["ticket"]],
                )
        measured[rank] = value
    return measured


def summarize(fin):
    dec = run_path(str(fin.parent / "read.py"))
    with gzip.open(HERE / "books.json.gz", "rt") as f:
        series = json.load(f)
    out = {}
    for m, info in series.items():
        data = info["prefixes"]
        total = {"10": 76, "11": 84}[m]
        assert len(data) == total + 1 and data[0]["contact"] is None
        for i, row in enumerate(data[1:], 1):
            t = row["contact"]
            sender, port, ordinal, clock, issue = t["sender"]
            assert issue & 7 == port
            if t["recipient"] is not None:
                recipient, credit, receipt = t["recipient"]
                assert receipt & 7 in (3, 4, 5) and receipt >> 3 == issue >> 3
            else:
                assert sender == 229 and i > info["marked"]
        state = None
        changes = []
        for j, row in enumerate(data):
            measure = readings(row, dec)
            spans = tuple(
                (v["caller"][1] - v["caller"][0], v["responder"][1] - v["responder"][0])
                if v
                else None
                for v in measure.values()
            )
            if spans != state:
                changes.append(
                    dict(prefix=j, contact=row["contact"], dated=measure, spans=spans)
                )
            state = spans
        out[m] = dict(
            totalPaidIssues=total, markedTerminalIssue=info["marked"], changes=changes
        )
    return out


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--parent", type=Path, default=HERE.parent)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions.")
    raw = json.dumps(summarize(args.parent), indent=2, sort_keys=True) + "\n"
    p = HERE / "readings.json"
    if args.record:
        p.write_text(raw)
    assert p.read_text() == raw
    print(
        "Verified the dated direct exchanges at each enrolled prefix of both 94th turns."
    )
