"""Read both clocks around the final surveyed payment and its single-issue control."""

from argparse import ArgumentParser
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def run(parent):
    old = run_path(str(parent / "read.py"))
    with gzip.open(HERE / "books.json.gz", "rt") as f:
        data = json.load(f)
    out = {}
    assert set(data) == {"10", "11"}
    for m, case in data.items():
        p, h = case["markedPayer"], case["markedRecipient"]
        assert (p, h) == ((116, 153) if m == "10" else (74, 105))
        debit, credit = case["payerEvent"], case["recipientEvent"]
        assert debit[2:4] == ["send", h] and credit[2:4] == ["receive", p]
        assert debit[4:] == credit[4:] and debit[4][0] == p
        assert (debit[1], credit[1]) == ((1857, 1822) if m == "10" else (1872, 1791))
        assert case["fundingAt229"] == [144, 144]
        full, held = case["fullTurn"], case["withheldTurn"]
        assert set(full) >= set(held)
        assert case["totalIssuesInTurn"] == sum(
            sum((b & 7) < 3 for b in bytes.fromhex(w)) for w in full.values()
        )
        for home, word in full.items():
            assert held.get(home, "") == (word[:-2] if int(home) in (p, h) else word)
        tables = {}
        for label, arm in case["arms"].items():
            assert arm["absorbed"] == 21 and arm["originalProbeGrants"] == {
                "26": 11,
                "144": 10,
            }
            assert arm["catcherCount"] == int(label in ("94", "rescue"))
            roots = arm["origins"]
            pages = {
                u: old["decode"](arm["words"][str(u)], roots[str(u)], u)
                for u in (45, 66)
            }
            paths = {
                u: [event for event in page if event["peer"] == 111 - u]
                for u, page in pages.items()
            }
            calls = list(old["pair"](paths[45], paths[66]))
            assert len(calls) == arm["issuedRequests"]
            readings = {}
            for i in (7, 8):
                request, trigger = calls[i - 1]
                reply, returned = next(
                    old["pair"](paths[66], paths[45], trigger["page"])
                )
                dates = [x["credit"] for x in (request, trigger, reply, returned)]
                if i == 7:
                    assert dates == [
                        1971,
                        1988,
                        1990,
                        1973 if m == "11" and label != "93" else 1974,
                    ]
                    assert request["ticket"] == [45, 0, 659] and reply["ticket"] == [
                        66,
                        2,
                        683,
                    ]
                else:
                    assert dates == [1974, 1991, 1993, 1978]
                    assert request["ticket"] == [45, 0, 660] and reply["ticket"] == [
                        66,
                        2,
                        684,
                    ]
                readings[str(i)] = dict(
                    caller=[dates[0], dates[3]], responder=dates[1:3]
                )
            tables[label] = dict(markCount=arm["catcherCount"], probe=readings)
        arms = case["arms"]
        assert arms["hold"]["words"] == arms["94"]["words"]
        assert arms["hold"]["origins"] == arms["94"]["origins"]
        assert arms["94"] == arms["rescue"] and set(arms) == {
            "93",
            "94",
            "hold",
            "rescue",
        }
        out[m] = dict(
            terminal=[p, h],
            payerCredit=debit[1],
            recipientCredit=credit[1],
            issuesInTurn=case["totalIssuesInTurn"],
            matched=debit[4],
            observations=tables,
        )
    return out


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("--parent", type=Path, default=HERE.parent)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    data = json.dumps(run(args.parent), sort_keys=True, indent=2) + "\n"
    p = HERE / "readings.json"
    if args.record:
        p.write_text(data)
    assert p.read_text() == data
    print(
        "Matched the two marked tickets and the seventh and eighth direct returns on all eight arms."
    )
