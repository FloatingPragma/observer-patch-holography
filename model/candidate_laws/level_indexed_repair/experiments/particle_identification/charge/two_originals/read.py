"""Blindly compare the captured copies, then verify the paid paths and source key."""

from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent


def compare(trial):
    report = trial["report"]
    cut, after = report["cut"], report["after"]
    a, b = (cut[u]["page"] for u in ("0", "11"))
    for u in ("0", "11"):
        book = report["direct"][u]
        assert cut[u]["stock"] == cut[u]["credit"] == 1
        assert [row["kind"] for row in book] == (
            ["opening", "credit", "debit", "credit"]
            if u == "0"
            else ["opening", "credit", "credit", "debit"]
        )
        assert [row["clock"]["credit"] for row in book] == (
            [0, 1, 1, 2] if u == "0" else [0, 1, 2, 2]
        )
        assert all(row["packetLabels"] == 7 for row in book[1:])
    ad, be = report["direct"]["0"], report["direct"]["11"]
    assert ad[2]["contact"] == be[2]["contact"] and ad[3]["contact"] == be[3]["contact"]
    assert ad[2]["grantsSincePrevious"] == [1]
    stamps = ad[3].get("acknowledged", [])
    assert stamps == (
        [
            dict(
                AdaAcknowledgementCredit=2,
                sources=[0, 1],
                writer=[str(a[0] // 2), a[0] % 2],
                writerCredit=a[1],
            )
        ]
        if a
        else []
    )
    assert after["0"]["page"] == (a or b) and after["11"]["page"] == (b or a)
    return a, b


def reconstruct(config, t):
    o = config["opening"]
    stock = o["stock"].copy()
    mask = o["mask"].copy()
    hand = o["hand"].copy()
    paid = defaultdict(bytearray)
    page = {}
    credit = Counter()
    report = t["report"]
    donors = ([24] * 3 if config["late"] else []) + [27, 9, 20, 23]
    if config["guide"] is not None:
        donors.append(config["guide"])
    n = len(donors)
    science, probe = t["science"], t["probe"]
    donors.extend([probe, science] if t["probeFirst"] else [science, probe])
    donors.append(0)
    assert donors == [u for u, _, _ in report["funding"]]

    def check_stage(record):
        assert {
            str(u): dict(words=w.hex(), page=page.get(u)) for u, w in paid.items() if w
        } == record

    for i, (u, version, units) in enumerate(report["funding"]):
        if i == n:
            check_stage(config["mount"])
        if i == len(donors) - 1:
            for site in (0, 11):
                capture = report["cut"][str(site)]
                assert (
                    capture["page"] == page.get(site)
                    and capture["words"] == paid[site].hex()
                )
                assert stock[site] == capture["stock"] and hand[site] == capture["hand"]
        # Each admission except the last starts at a complete clearance. A single
        # extra unit therefore has at most one mechanically eligible payer.
        assert max(stock) <= 1 and units == [1] and len(paid[u]) == version
        stock[u] += 1
        while stock[u] > 1:
            side = hand[u]
            v = o["doors"][u][side]
            assert v < 38
            slot = o["priority"][v].index(u)
            paid[u].append(8 * mask[u] + side)
            paid[v].append(8 * mask[u] + 3 + slot)
            hand[u] = (side + 1) % 3
            stock[u] -= 1
            stock[v] += 1
            credit[v] += 1
            joined = mask[u] | mask[v]
            if joined != mask[v] and joined == 3:
                assert v not in page
                page[v] = [v, credit[v]]
            elif v not in page and u in page:
                page[v] = page[u]
            mask[v] = joined
            if i == len(donors) - 1 and v == 0 and credit[v] == 2:
                break
            u = v
    check_stage(report["sourceBooks"])


def main():
    with gzip.open(HERE / "books.json.gz", "rt") as stream:
        books = json.load(stream)
    assert len(books) == 12 and sum(len(g["trials"]) for g in books) == 168
    base = books[0]["opening"]
    graph = [[38 if h == 40 else h for h in row] for row in base["doors"][:38]]
    channels = run_path(str(HERE.parents[1] / "fresh_capture" / "read.py"))["channels"](
        graph
    )
    ternary = channels[-1][1]
    assert [ternary[v] for v in (6, 12, 4, 34)] == [1, 0, 2, 0]
    all_settings = set()
    by_priority = defaultdict(set)
    totals = Counter()
    for g in books:
        late, guide, reverse = g["late"], g["guide"], g["reverse"]
        all_settings.add((late, guide, reverse))
        source = {6: [9, 1 + int(late)], 12: [23, 1], 3: None}
        reference = {4: source[6], 34: source[12], 14: None}
        cases = set()
        for t in g["trials"]:
            s, p = t["science"], t["probe"]
            a, b = compare(t)
            cases.add((s, p, t["probeFirst"]))
            assert (
                a == (source[guide] if guide is not None else source[s])
                and b == reference[p]
            )
            reconstruct(g, t)
            out = t["report"]["after"]
            by_priority[reverse].add((out["0"]["words"], out["11"]["words"]))
            if guide is None and s != 3 and p != 14:
                totals["same" if a == b else "different"] += 1
            if guide is not None and s != 3:
                assert a != source[s]
                totals["guide beats rival"] += 1
        assert cases == {
            (s, p, i)
            for s in (6, 12, 3)
            if s != guide
            for p in (4, 34, 14)
            for i in (False, True)
        }
    assert len(all_settings) == 12 and all(
        len(vals) == 1 for vals in by_priority.values()
    )
    assert totals == {"same": 16, "different": 16, "guide beats rival": 48}
    print("168 verified experiments; all paths and absolute local dates reproduced.")
    print("Two independent captures on clear guides:", dict(totals))
    print("Writer 9's paid clock shift 1→2 appears on both separately released copies.")
    print(
        "Typed source credits at science pockets 6/12 and reference pockets 4/34:",
        [ternary[v] for v in (6, 12, 4, 34)],
    )


if __name__ == "__main__":
    assert __debug__
    main()
