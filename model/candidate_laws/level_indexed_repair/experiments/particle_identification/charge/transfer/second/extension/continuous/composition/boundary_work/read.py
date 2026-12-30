"""Read the integer boundary balance and calibrated source labels on the same trials."""

from collections import Counter
from itertools import product
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
experiment = run_path(str(HERE.parent / "read.py"))
previous = experiment["prior"]
load = previous["prior"]["book"]
Y, X, OUT = experiment["Y"], experiment["X"], previous["OUT"]


def receipts(words, roster):
    sent, got = Counter(), Counter()
    for name, marks in words.items():
        u = int(name)
        outs, ins = roster[name]
        for k in bytes.fromhex(marks):
            assert k in range(6)
            if k < 3:
                sent[u, outs[k]] += 1
            else:
                got[ins[k - 3], u] += 1
    assert (
        sent == got
    )  # No collector issues on these paired flights and no missing working receipt.
    return got


def net(edges, region):
    return sum(n * (int(v in region) - int(u in region)) for (u, v), n in edges.items())


def read_pairs():
    captures = load(HERE.parent / "books.json.gz")
    reports = load(HERE.parent / "reports.json.gz")
    full_panels = experiment["LREG"], experiment["RREG"]
    assert full_panels[0].isdisjoint(full_panels[1])
    assert not set(experiment["LEFT"] + experiment["RIGHT"]) & (
        full_panels[0] | full_panels[1]
    )
    categories = Counter()
    for priority, roster in enumerate(captures["rosters"]):
        for gap in (0, 1):
            opening = captures["openings"][f"{priority}/{gap}"]
            cold = previous["panel"](opening, roster, Counter(), Counter())
            for s, t in product(experiment["LEFT"], experiment["RIGHT"]):
                case = captures["cases"][f"{priority}/{gap}/{s}/{t}"]
                paid = receipts(case["words"], roster)
                credits = Counter()
                for (_, v), n in paid.items():
                    credits[v] += n
                after = previous["panel"](case["prices"], roster, paid, credits)
                # The held-price readings independently give the local holding on each cut.
                # Checking singletons proves the balance for every union by additivity.
                for u in cold:
                    assert net(paid, {u}) == after[u][0] - cold[u][0] - int(
                        u == s
                    ) - int(u == t)
                at_y, at_x = (net(paid, {u}) for u in (Y, X))
                local = tuple(net(paid, region) for region in full_panels)
                assert (at_y, at_x) == (
                    int(s is not None and not gap),
                    int(t is not None and not gap),
                )
                assert local == (int(s is not None), int(t is not None and not gap))
                assert net(paid, {Y, X}) == at_y + at_x
                if s is None or t is None:
                    continue
                terminal = reports[f"{priority}/{gap}/0/{s}/{t}"]["Y"]
                assert len(terminal) == 8
                prices = []
                for a, b in zip(terminal[::2], terminal[1::2], strict=True):
                    assert {a, b} == {experiment["IN"], 32674328}
                    prices.append(1 if a == experiment["IN"] else 3)
                signs = (prices[0] - prices[1]) // 2, (prices[2] - prices[3]) // 2
                assert signs == (experiment["sign"](s), experiment["sign"](t))
                categories[gap, (at_y, at_x), local, signs] += 1
    assert len(categories) == 18 and set(categories.values()) == {2}


def read_custody():
    archive = load(HERE.parents[1] / "custody/books.json.gz")
    earlier = load(HERE.parents[1] / "books.json.gz")
    for p, challenges in enumerate(archive["rosters"]):
        roster = earlier["rosters"][p] | challenges
        assert all(roster[u] == v for u, v in earlier["rosters"][p].items())
        for s in previous["SOURCES"]:
            for mode, arrival, fresh, spends in (
                ("retained", 1, 0, 1),
                ("withdrawn", 1, 0, 0),
                ("local-refill", 1, 0, 1),
                ("early-divert", 1, 1, 1),
                ("late-divert", 1, 1, 1),
                ("double-divert", 1, 1, 0),
                ("held", 0, 0, 0),
                ("held-relay", 0, 1, 1),
            ):
                case = archive["cases"][f"{p}/{s}/{mode}"]
                assert net(receipts(case["arrival"], roster), {Y}) == arrival
                assert net(receipts(case["intervention"], roster), {Y}) == fresh
                payments = receipts(case["trials"]["0"]["books"], roster)
                assert payments[Y, OUT] == spends


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    read_pairs()
    read_custody()
    print(
        "All nine enrolled sign pairs have the same direct balances (1,1), and (0,0) with both gaps."
    )
    print(
        "64 paired exposures and 48 custody controls reproduce from the independent local books."
    )
