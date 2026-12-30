"""Audit the local exchange, the seven work scales and all later payments."""
from collections import Counter
import gzip
from hashlib import sha256
from itertools import groupby, product
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
SIX = run_path(str(HERE / "transfer.py"))
OLD = SIX["OLD"]
DIGEST = "e23f7ac7e80c9ef75a6433a36842c80e74576db080df350356f364486ace5b8d"
TRANSFER = "c5279f4184a92c4bac3397010eb61f1c4e86ed213d2d2867d01efbea1432ed29"


def inventory(pages, early):
    """Changes relative to the common opening, including all early payments."""
    issued, received = Counter(), Counter()
    for p, q, *_ in early:
        issued[p] += 1
        received[q] += 1
    for name, (pre, extra, _) in pages.items():
        word = bytes.fromhex(pre + extra)
        deliveries = sum(a % 8 >= 3 for a in word)
        received[int(name)] += deliveries
        issued[int(name)] += len(word)-deliveries
    return issued, received


def same_future(expected, replacement):
    assert expected.keys() == replacement.keys()
    for name, parts in expected.items():
        assert parts[2] == replacement[name][2], name


def stop(chart, pages, reader, tick):
    a, _, _, s = reader
    paid = bytes.fromhex(pages[str(a)][0])
    groups = [tuple(x % 8 for x in block) for _, block in
              groupby(paid, key=lambda x: x % 8 >= 3)]
    mark = 3+chart[a][1].index(s)
    assert sum(group.count(mark) for group in groups) == tick
    assert mark in groups[-2] and max(groups[-1]) < 3


def compare(group, chart, readers, circuits, i, tick, ordinary, timing, n):
    assert set(group) == {"blank", "early", "first", "both"}
    a, c, p, _ = readers[i]
    ring = set(circuits[i])
    assert len(ring) == 7 and len(chart) == 166
    blank = group["blank"]["pages"]
    arm = "-"*i + ("o" if tick == 3 else "f") + "-"*(2-i)
    panels = {k: blank | row["pages"] for k, row in group.items()}
    bills, doors, count, complete = {}, {}, {}, {}
    for key, row in group.items():
        pages = panels[key]
        setting = arm if key == "early" else "---"
        opening = row["opening"]
        assert opening == ordinary[setting][0]
        if key != "early":
            assert all(parts[0] == blank[u][0] for u, parts in pages.items())
        stop(chart, pages, readers[i], tick)
        legs = {"first": [(c, a)], "both": [(c, a), (a, c)]}.get(key, [])
        assert [(u, v) for u, v, *_ in row["payments"]] == legs
        action = {u: [] for u in chart}
        for u, v, issue, receipt, *_ in row["payments"]:
            assert chart[u][0][issue % 8] == v
            assert receipt % 8 == 3+chart[v][1].index(u) and issue//8 == receipt//8
            action[u].append(issue)
            action[v].append(receipt)
        assert all(bytes(action[int(u)]).hex() == parts[1] for u, parts in pages.items())
        raw = {u: "".join(triple) for u, triple in pages.items()}
        if not legs:
            assert raw == ordinary["---"][1] | ordinary[setting][1]
        complete[key], _ = OLD["validate_release"](chart, circuits, setting, [opening, raw, {}])
        count[key] = inventory(pages, opening)
        # Exclude every circuit site as a responder. None of the auxiliary
        # operations crosses the circuit boundary.
        paths, traces = timing
        histories, dates = SIX["measure"](paths, chart, complete[key], circuits, n)
        assert histories == traces
        SIX["witness"](chart, complete[key], dates, readers, n)

        assert set(map(int, row["offers"])) == ring
        bills[key], doors[key] = {}, {}
        for u in ring:
            bid, extra = row["offers"][str(u)]
            price = OLD["bill"](u, chart, bid)
            assert OLD["bill"](u, chart, extra) == price-1
            assert bid[1] == extra[1]
            bills[key][u] = price
            first = bytes.fromhex(bid[1][str(u)])[0] % 8
            doors[key][u] = chart[u][0][first]
        length, bid = row["following"]
        word = bytes.fromhex(pages[str(a)][2])
        assert all(w % 8 >= 3 for w in word[:length]) and word[length] % 8 < 3
        assert (3+chart[a][1].index(p)) in [x % 8 for x in word[:length]]
        assert OLD["bill"](a, chart, bid) == (11 if key in ("both", "early") else 10)

    assert bills["blank"] == bills["early"] == bills["both"]
    assert bills["blank"][c] == 11 and bills["blank"][a] == 12
    assert bills["first"] == bills["blank"] | {c: 12, a: 11}
    assert doors["blank"][a] == c and doors["blank"][c] == a
    for u in ring:
        contacts = chart[u][0]
        start = contacts.index(doors["blank"][u])
        for arm, senders in (("early", (a, c)), ("first", (c,)), ("both", (a, c))):
            assert doors[arm][u] == contacts[(start + (u in senders)) % 3]
    assert count["early"] == count["both"]
    for measured, base in zip(count["both"], count["blank"], strict=True):
        assert measured == base + Counter([a, c])
    same_future(panels["early"], panels["both"])
    # The first leg alone can be an ordinary payment moved forward.
    # Check the only possible reordering at A against its priority.
    different = {u for u in chart if complete["first"][u] != complete["blank"][u]}
    assert different == ({a} if chart[a][1].index(p) < chart[a][1].index(c) else set())


def check():
    raw = gzip.decompress((HERE / "loan.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == DIGEST
    data = json.loads(raw)
    normal = SIX["load"]("transfer.json.gz", TRANSFER)
    for level, rev in product((202, 5), (0, 1)):
        ordinary = normal[f"{level}/{rev}"]
        loop, readers, circuits, chart, _ = SIX["DESIGN"]["layout"](level)
        books = {int(u): bytes.fromhex(w) for u, w in ordinary["---"][1].items()}
        n = 9 if level == 202 else 5
        targets = [(q, u) for u, _, p, s in readers for q in (p, s)]
        paths = SIX["routes"](chart, books, circuits, loop, targets, n)
        traces, _ = SIX["measure"](paths, chart, books, circuits, n)
        for i, tick in product(range(3), (3, 4) if level == 202 else (3,)):
            group = data.pop(f"{level}/{rev}/{i}/{tick}")
            compare(group, chart, readers, circuits, i, tick, ordinary, (paths, traces), n)
    assert not data
    print("18 matched continuations, 504 local purchases and controls, 72 next prices")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    check()
