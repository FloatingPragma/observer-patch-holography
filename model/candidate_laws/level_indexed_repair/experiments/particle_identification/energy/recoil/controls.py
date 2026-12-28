"""Read every ticket and local arrival order of the serial and independent clock controls."""

from collections import Counter
import gzip
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent


def archive(name):
    return json.loads(gzip.decompress((HERE / (name + ".json.gz")).read_bytes()))


def ledger(pages, chart):
    paid, received = {}, {}
    views = {}
    for home, raw in pages.items():
        u = int(home)
        counts = Counter()
        credit = 0
        intake = []
        for word in bytes.fromhex(raw):
            assert word < 6
            if word < 3:
                counts["out", word] += 1
                paid[u, word, counts["out", word]] = (chart[home][0][word], credit)
            else:
                v = chart[home][1][word - 3]
                side = chart[str(v)][0].index(u)
                counts["in", word] += 1
                credit += 1
                received[v, side, counts["in", word]] = (u, credit)
                intake.append(v)
        views[u] = intake
    assert paid.keys() == received.keys()
    assert all(v == received[key][0] for key, (v, _) in paid.items())
    return paid, views


def verify():
    chart = json.loads((HERE / "control-chart.json").read_bytes())
    for cases in archive("serial-books").values():
        arms = cases["arms"]
        a = arms["joint"]["pages"]
        reference, _ = ledger(a, chart)
        for s in ("serial01", "serial10"):
            b = arms[s]["pages"]
            assert reference == ledger(b, chart)[0]
            different = [u for u in a if a[u] != b[u]]
            assert (
                len(different) == 1
                and [int(different[0])] == arms[s]["differentEarlierBooks"]
            )
        assert (
            sum(len(bytes.fromhex(row[-1])) for row in cases["thirdProbe"].values())
            == 10
        )
    for site, fixture in archive("clock-books").items():
        pilot = fixture["pilotPath"][-2]
        for name, arm in fixture["arms"].items():
            _, v = ledger(arm["pages"], chart)
            record = v.get(int(site), [])
            assert record == arm["receiverPayers"]
            assert (pilot in record) == name.endswith("/1")
        solo = fixture["arms"]["solo/1"]["receiverPayers"]
        assert (
            solo[0] == pilot
            and solo[::-1] == fixture["arms"]["joint/1"]["receiverPayers"]
        )
    shared = archive("common-books")
    R = shared["receiver"]
    p, q = (path[-2] for path in shared["leads"])
    for group in shared["arms"].values():
        tickets = {}
        for label, arm in group.items():
            tickets[label], views = ledger(arm["pages"], chart)
            assert views[R] == arm["receiverPayers"]
            assert (
                views[R]
                == {
                    "joint": [q, p],
                    "serial01": [p, q],
                    "serial10": [q, p],
                    "solo0": [p],
                    "solo2": [q],
                }[label]
            )
        assert len(tickets["joint"]) == 31
        assert tickets["joint"] == tickets["serial01"] == tickets["serial10"]
        assert (
            group["joint"]["receiverFunding"]
            == group["serial10"]["receiverFunding"][::-1]
        )
    print(
        "Recoil controls: all matched tickets, two independent timing reversals and four common-receiver comparisons."
    )


if __name__ == "__main__":
    verify()
