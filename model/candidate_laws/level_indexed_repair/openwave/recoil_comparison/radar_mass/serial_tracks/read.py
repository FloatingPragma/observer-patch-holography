"""Read both participants' tickets at every science and follow-up contact."""

import argparse
from collections import Counter
import gzip
from itertools import pairwise
import json
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
reader = runpy.run_path(str(HERE.parent.parent / "port_tracks/read.py"))
read, follow, task, append = (
    reader[n] for n in ("read", "follow", "task", "append_books")
)


def data(name):
    return json.loads(gzip.decompress((HERE / name).read_bytes()))


def report_echo(bank, prior, roster, caller, expected):
    edges, views = read(bank[str(caller)], roster, prior)
    assert edges == Counter(pairwise(expected)) and len(expected) == 3
    actual = [caller]
    index = Counter()
    for _ in range(2):
        u = actual[-1]
        outgoing = views[u][index[u]]
        assert not outgoing[0]
        index[u] += 1
        v = outgoing[1]
        incoming = views[v][index[v]]
        assert incoming[0] and incoming[1] == u and incoming[4] == outgoing[4]
        index[v] += 1
        actual.append(v)
    assert actual == expected and all(
        len(view) == index[u] for u, view in views.items()
    )
    return dict(route=actual, callerCredits=[x[3] for x in views[caller]])


def decode():
    source = data("books.json.gz")
    echoes = data("echoes.json.gz")
    d = source["layout"]
    assert source["level"] == 0 and source["working"] == 38 and echoes["layout"] == d
    a, b, stop, witness = [d[k] for k in ("A", "B", "stop", "witness")]
    end = d["route"][-1]
    summary = {}
    for order in ("standard", "reversed"):
        book, roster = [source["modes"][order][k] for k in ("books", "roster")]
        questions = echoes["modes"][order]["books"]
        whole = book["whole"]["flight"]
        path, views = follow(whole, roster)
        assert path == d["route"] and path.count(a) == path.count(b) == 2
        for mode, shot in book.items():
            assert shot["openingResidents"] == 38 - 2 - int(mode == "interrupted")
        contacts = [
            (i, v, path[i - 1])
            for i, v in enumerate(path[1:-1], 1)
            if path[i - 1] == path[i + 1]
        ]
        assert [u for _, u, _ in contacts] == [a, b, a, b]
        receipts = Counter()
        last_side = {}
        hits = []
        for i, u, partner in contacts:
            now = receipts[u]
            incoming, outgoing = views[u][2 * now : 2 * now + 2]
            assert incoming[:2] == (True, partner) and outgoing[:2] == (False, partner)
            assert incoming[3] == outgoing[3] == now + 1
            paid_side = outgoing[4][1]
            assert roster[str(u)][0][paid_side] == partner
            if u in last_side:
                assert paid_side == (last_side[u] + 1) % 3
            last_side[u] = paid_side
            receipts[u] += 1
            hits.append(
                dict(
                    observer=u,
                    fromAndTo=partner,
                    arrivalContact=i,
                    credit=now + 1,
                    receivedTicket=list(incoming[4]),
                    paidTicket=list(outgoing[4]),
                )
            )
        assert views[end][0][:4] == (True, path[-2], 1, 1)
        task(book["whole"]["tasks"], whole, roster, end, witness, True)
        for mode, expected in (("dark", False), ("direct", True)):
            assert not book[mode]["flight"]
            task(book[mode]["tasks"], {}, roster, end, witness, expected)
        case = book["interrupted"]
        left, _ = follow(case["flight"], roster)
        right, _ = follow(case["finish"], roster, case["flight"])
        assert left[-1] == right[0] == stop and left + right[1:] == path
        assert [u for u in left if u in (a, b)] == [a, b, a]
        task(case["tasks"], case["flight"], roster, end, witness, False)
        resumed = append(case["flight"], case["finish"])
        assert resumed == whole
        task(case["resumedTasks"], resumed, roster, end, witness, True)
        controls = {}
        for mode, prior in (
            ("whole", whole),
            ("dark", {}),
            ("direct", {}),
            ("interrupted", case["flight"]),
            ("resumed", resumed),
        ):
            menu = (
                questions["interrupted"]["resumed"]
                if mode == "resumed"
                else questions[mode]
            )
            if mode in ("whole", "resumed"):
                routes = ([a, b, a], [b, a, b])
            elif mode == "interrupted":
                routes = ([a, b, 11], [b, 11, b])
            else:
                routes = ([a, 16, a], [b, 3, b])
            controls[mode] = [
                report_echo(menu, prior, roster, u, trace)
                for u, trace in zip((a, b), routes, strict=True)
            ]
            if mode in ("whole", "resumed"):
                assert all(entry["callerCredits"] == [2, 3] for entry in controls[mode])
        current = dict(
            start=path[0],
            end=end,
            witness=witness,
            paidContacts=len(path) - 1,
            impacts=hits,
            interruption=dict(site=stop, before=len(left) - 1, after=len(right) - 1),
            questions=controls,
        )
        if summary:
            assert current == summary
        summary = current
    return summary


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    if not __debug__:
        cli.error("Enable assertions")
    raw = json.dumps(decode(), indent=2, sort_keys=True) + "\n"
    path = HERE / "readings.json"
    if args.record:
        with path.open("x") as dest:
            dest.write(raw)
    assert raw == path.read_text()
    print(
        "Four local reversals, interruption, restored tasks and two post-flight echoes verified."
    )
