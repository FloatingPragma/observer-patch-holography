"""Check the common intake and reconstruct each single-surplus flight from both tickets."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FLIGHTS = {
    6: [6, 21, 32, 25, 8, 5, 0],
    4: [4, 1, 10, 19, 16, 5, 0],
    12: [12, 15, 10, 19, 16, 5, 0],
    34: [34, 29, 30, 19, 16, 5, 0],
    5: [5, 0],
}


def retrace(c, t, donor):
    o = c["opening"]
    stock = o["stock"].copy()
    mask = o["mask"].copy()
    hand = o["hand"].copy()
    words = defaultdict(bytearray)
    dates = Counter()
    pages = {}
    funding = ([24] * 3 if c["late"] else []) + [27, 9, 20, 23]
    if c["guide"] is not None:
        funding.append(c["guide"])
    cuts = len(funding)
    funding.extend((donor, 0, 11))

    def packed():
        return {
            str(u): dict(words=w.hex(), page=pages.get(u))
            for u, w in words.items()
            if w
        }

    for i, (giver, version, amounts) in enumerate(t["funding"]):
        if i == cuts:
            assert packed() == c["mount"]
        assert amounts == [1] and giver == funding[i] and max(stock) <= 1
        assert len(words[giver]) == version
        stock[giver] += 1
        path = [giver]
        u = giver
        while stock[u] > 1:
            side = hand[u]
            v = o["doors"][u][side]
            assert v < 38
            path.append(v)
            words[u].append(8 * mask[u] + side)
            words[v].append(8 * mask[u] + 3 + o["priority"][v].index(u))
            stock[u] -= 1
            stock[v] += 1
            dates[v] += 1
            hand[u] = (side + 1) % 3
            new = mask[u] | mask[v]
            if new == 3 and new != mask[v]:
                assert v not in pages
                pages[v] = [v, dates[v]]
            elif v not in pages and u in pages:
                pages[v] = pages[u].copy()
            mask[v] = new
            if i == cuts + 2 and v == 0:
                break
            u = v
        if i >= cuts:
            assert path == (FLIGHTS[donor], [0, 11], [11, 0])[i - cuts]
            stage = t[("caught", "forwarded", "returned")[i - cuts]]
            for v in (0, 11):
                actual = stage[str(v)]
                assert (
                    actual["page"],
                    actual["words"],
                    actual["credit"],
                    actual["stock"],
                    actual["hand"],
                ) == (pages.get(v), words[v].hex(), dates[v], stock[v], hand[v])
    assert len(t["funding"]) == len(funding) and packed() == t["paid"]


def panels(t):
    return [t[k] for k in ("caught", "forwarded", "returned", "witnesses")]


def common_ticket(t):
    a = t["caught"]["0"]["journal"][-1]
    assert (
        a["clock"]["credit"] == 1
        and a["contact"] == [["2", 1], 0, 1]
        and a["packetLabels"] == 7
    )
    final = t["returned"]
    ada, bea = (final[k]["journal"] for k in ("0", "11"))
    assert (
        ada[2]["contact"] == bea[1]["contact"]
        and bea[2]["contact"] == ada[3]["contact"]
    )
    assert ada[2]["grantsSincePrevious"] == bea[2]["grantsSincePrevious"] == [1]
    assert ada[-1]["clock"]["credit"] == 2
    copied = t["caught"]["0"]["page"]
    assert final["0"]["page"] == final["11"]["page"] == copied
    expected = (
        []
        if copied is None
        else [
            dict(
                sources=[0, 1],
                writer=[str(copied[0] // 2), copied[0] % 2],
                writerCredit=copied[1],
                AdaAcknowledgementCredit=2,
            )
        ]
    )
    assert t["witnesses"] == ada[3].get("acknowledged", []) == expected


def low(trial):
    """Project the source and probe words at every register onto paid doors."""
    return {
        u: [w % 8 for w in bytes.fromhex(v["words"])] for u, v in trial["paid"].items()
    }


def main():
    with gzip.open(HERE / "books.json.gz", "rt") as f:
        records = json.load(f)
    assert len(records) == 16 and sum(len(c["trials"]) for c in records) == 64
    graph = [
        [38 if v == 40 else v for v in row]
        for row in records[0]["opening"]["doors"][:38]
    ]
    q = run_path(str(HERE.parents[2] / "fresh_capture" / "read.py"))["channels"](graph)[
        -1
    ][1]
    assert [q[u] for u in (6, 4, 12, 34)] == [1, 2, 0, 0]
    normal = {}
    for c in records:
        trials = c["trials"]
        guide = c["guide"]
        assert set(map(int, trials)) == (
            {6, 4, 12, 34, 5}
            if guide is None
            else ({6, 5} if guide == 12 else {4, 12, 34, 5})
        )
        page = {
            6: [9, 1 + c["late"]],
            4: [9, 1 + c["late"]],
            12: [23, 1],
            34: [23, 1],
            5: None,
        }
        for d, t in trials.items():
            u = int(d)
            retrace(c, t, u)
            common_ticket(t)
            assert t["caught"]["0"]["page"] == (
                None if c["uniform"] else page[guide or u]
            )
        key = c["late"], c["reverse"]
        if guide is None and not c["uniform"]:
            normal[key] = trials
            assert panels(trials["6"]) == panels(trials["4"])
            assert panels(trials["12"]) == panels(trials["34"])
            assert panels(trials["6"]) != panels(trials["12"])
        if c["uniform"]:
            assert all(panels(t) == panels(trials["5"]) for t in trials.values())
    for c in records:
        if c["uniform"]:
            for donor, t in c["trials"].items():
                marked = normal[c["late"], c["reverse"]][donor]
                assert low(t) == low(marked) and t["funding"] == marked["funding"]
    print(
        "64 ordinary trials. Every qualified pocket made six science payments to the same 5→0 ticket."
    )
    print(
        "Fixed detector and its paid return: + and − both report writer 9; both zero donors report writer 23."
    )
    print(
        "Prejoining the marks preserves every paid door while all four full detector reports agree."
    )


if __name__ == "__main__":
    assert __debug__
    main()
