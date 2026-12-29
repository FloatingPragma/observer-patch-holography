"""Read the payable tasks, original tickets and two observers' echo intervals."""

from argparse import ArgumentParser
from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def contacts(rows, h, roster):
    order = []
    for debit, receipt in rows:
        assert debit & 7 < 3 <= receipt & 7 < 6 and debit >> 3 == receipt >> 3
        peer = roster[str(h)]["near"][debit & 7]
        assert roster[str(peer)]["priority"][(receipt & 7) - 3] == h
        order.append(peer)
    return order


def read(base):
    decoder = run_path(str(base / "read.py"))
    data = json.loads(gzip.decompress((HERE / "receipts.json.gz").read_bytes()))
    receipt_reader = run_path(str(base.parent.parent / "named_prices/read.py"))[
        "payments"
    ]
    roster = data["roster"]
    output = {}
    for alignment, group in data["deck"].items():
        earlier = receipt_reader(group["alignment"], roster)
        assert (
            Counter({e: len(v) for e, v in earlier.items()})
            == {
                "native": {},
                "17-ready": {(17, 28): 1, (17, 32): 1},
                "1-ready": {(1, 4): 1},
            }[alignment]
        )
        for mode, row in group["cases"].items():
            traffic = receipt_reader(row["transfer"], roster)
            events = row["transferEvents"]
            send = {
                (e[4][0], e[4][1], e[4][2]): e
                for tape in events.values()
                for e in tape
                if e[2] == "send"
            }
            receive = {
                (e[4][0], e[4][1], e[4][2]): e
                for tape in events.values()
                for e in tape
                if e[2] == "receive"
            }
            assert set(send) == set(receive) and len(send) == sum(
                map(len, traffic.values())
            )
            for ticket, e in send.items():
                f = receive[ticket]
                assert f[3] == ticket[0] and f[5] == e[5]
            tickets6 = [
                {
                    "payer": e[3],
                    "ticket": e[4],
                    "issueCredit": send[tuple(e[4])][1],
                    "receiptCredit": e[1],
                    "payload": e[5],
                }
                for e in events.get("6", [])
                if e[2] == "receive"
            ]
            sdata = {}
            for h, peer, target in ((3, 8, 95), (6, 1, 134)):
                key = str(h)
                assay = row["work"][key]
                order = contacts(assay["paid"] + [assay["firstRecharge"]], h, roster)
                assert len(set(order[:3])) == 3 and all(
                    v == order[i % 3] for i, v in enumerate(order)
                )
                d = order.index(peer) + 1
                # One grant marks this independent measurement; refusal then leaves
                # just the resident unit. The final issue requires a fresh recharge.
                s = len(order) - 2
                assert assay["refusal"]["version"] - assay["begin"]["version"] == s + 1
                assert assay["end"]["version"] - assay["refusal"]["version"] == 1
                assert (
                    len({assay[k]["credit"] for k in ("begin", "refusal", "end")}) == 1
                )
                if h == 6:
                    assert assay["begin"] == row["after6"]
                money = []
                for g in (0, 1, 2):
                    trial = row["caps"][str(g)][key]
                    seq = contacts(trial["paid"], h, roster)
                    assert trial["begin"] == assay["begin"]
                    assert (
                        len(seq) == trial["end"]["version"] - trial["begin"]["version"]
                    )
                    assert trial["end"]["credit"] == trial["begin"]["credit"]
                    assert all(v == order[i % 3] for i, v in enumerate(seq))
                    assert len(seq) == min(s + g, d + 3 * (target - 1))
                    assert seq.count(peer) == trial["hits"]
                    if trial["hits"] == target:
                        money.append(g)
                required = max(0, d + 3 * (target - 1) - s)
                assert money and min(money) == required
                sdata[h] = [s, d, required]
            a, b = row["before6"], row["after6"]
            assert (
                b["credit"] - a["credit"]
                == b["version"] - a["version"]
                == len(tickets6)
            )
            assert sdata[3] == [283, 3, 2] and sdata[6] == [
                400 + len(tickets6),
                3,
                2 - len(tickets6),
            ]
            endpoint = {
                h: decoder["decode"](row["echo"][str(h)], row["origins"][str(h)], h)
                for h in (45, 66)
            }
            paths = {
                h: [e for e in p if e["peer"] == 111 - h] for h, p in endpoint.items()
            }
            calls = list(decoder["pair"](paths[45], paths[66]))
            dates = []
            for n in (7, 8):
                issue, arrive = calls[n - 1]
                reply, end = next(decoder["pair"](paths[66], paths[45], arrive["page"]))
                assert issue["ticket"] == [45, 0, 652 + n] and reply["ticket"] == [
                    66,
                    2,
                    676 + n,
                ]
                dates.append([e["credit"] for e in (issue, arrive, reply, end)])
            assert dates[1] == [1974, 1991, 1993, 1978] and dates[0][:3] == [
                1971,
                1988,
                1990,
            ]
            output[f"{alignment}/{mode}"] = dict(
                paidTo6=tickets6, work=sdata, seventh=dates[0]
            )
    expected = {
        "native/hold": 3,
        "native/19": 2,
        "native/17-turn": 3,
        "17-ready/hold": 2,
        "17-ready/19": 2,
        "17-ready/17": 3,
        "1-ready/hold": 2,
        "1-ready/1": 2,
        "1-ready/19": 2,
    }
    for key, want in expected.items():
        assert output[key]["seventh"][3] - 1971 == want
    first, second = [output[f"17-ready/{m}"] for m in ("19", "17")]
    assert first["work"] == second["work"]
    assert (
        first["paidTo6"][0]["receiptCredit"]
        == second["paidTo6"][0]["receiptCredit"]
        == 2280
    )
    assert first["paidTo6"][0]["payload"] == second["paidTo6"][0]["payload"] == 31
    both, reverse = [output[f"17-ready/{m}"] for m in ("19+17", "17+19")]
    assert both["work"] == reverse["work"] and both["seventh"] == reverse["seventh"]
    assert [v["payer"] for v in both["paidTo6"]] == [19, 17] and [
        v["payer"] for v in reverse["paidTo6"]
    ] == [17, 19]
    return output


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--source", type=Path, default=HERE.parents[1])
    p.add_argument("--record", action="store_true")
    args = p.parse_args()
    if not __debug__:
        p.error("Enable assertions.")
    payload = json.dumps(read(args.source.resolve()), sort_keys=True, indent=2) + "\n"
    out = HERE / "readings.json"
    if args.record:
        out.write_text(payload)
    assert payload == out.read_text()
    print(
        "Verified the equal work curves, held budgets, source tickets, order control and distinct seventh returns."
    )
