"""Verify the two products, the emitter's local balance and the funding alternatives."""

from collections import Counter
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
RET = runpy.run_path(str(HERE.parent / "read.py"))
BASE = RET["PRIOR"]
decode = runpy.run_path(str(HERE.parent / "field/read.py"))["field_tickets"]


def local_words(row):
    words = {}
    for cut in row["cuts"]:
        for u, tape in cut["entries"].items():
            words[u] = words.get(u, "") + tape
    return words


def staggered(first, delayed, pair, roster, source):
    second = delayed["second"]
    words = local_words(first)
    assert words == delayed["first"] and second["grants"] == [source]
    traffic, credits = decode(words, roster)
    assert second["cold"] == first["cuts"][-1]["panel"]
    price = BASE["PRICES"]
    ready = price(second["cold"], roster, traffic, credits)
    stock = price(second["admission"], roster, traffic, credits)
    assert stock == {u: (n + int(u == source), h) for u, (n, h) in ready.items()}
    for cut in second["cuts"]:
        transfers, dates = decode(cut["entries"], roster)
        assert len(transfers) == 1
        (((a, b), count),) = transfers.items()
        assert count == 1
        n, h = stock[a]
        assert n >= 2 and roster[str(a)][0][h] == b
        stock[a] = (n - 1, (h + 1) % 3)
        stock[b] = (stock[b][0] + 1, stock[b][1])
        traffic.update(transfers)
        credits.update(dates)
        assert price(cut["panel"], roster, traffic, credits) == stock
    for u, tape in local_words(second).items():
        words[u] = words.get(u, "") + tape
    assert words == local_words(pair)
    assert second["cuts"][-1]["panel"] == pair["cuts"][-1]["panel"]


def main():
    data = BASE["load"](HERE / "books.json.gz")
    separated = BASE["load"](HERE / "separate.json.gz")
    ring, rim = data["ring"], data["rim"]
    sites = ring + rim
    meter = RET["effective_meter"](sites)
    assert len(data["groups"]) == len(separated) == 2
    for order, (group, later) in enumerate(zip(data["groups"], separated, strict=True)):
        roster, cases = group["roster"], group["cases"]
        assert len(cases) == 14
        read = {k: BASE["track"](v, roster, sites, meter)[0] for k, v in cases.items()}
        assert read["blank"] == [({}, {})]
        assert all(row["cold"] == cases["blank"]["cold"] for row in cases.values())
        for i in (2, 5):
            source = ring[i]
            first, second = ring[i - 1], ring[(i + 1) % 6]
            mid = ring[(i + 2) % 6]
            ca, cb = rim[i - 1], rim[(i + 2) % 6]
            s = meter[i]
            assert meter[i - 1] == s == -meter[(i + 1) % 6]
            joint = {first: s, second: -s, source: 2 * s}, {first: 1, second: 1}
            final = {ca: s, cb: -s, source: 2 * s}, {ca: 1, cb: 1}
            pair, held = (cases[f"{i}/{name}"] for name in ("pair", "held"))
            assert pair["grants"] == held["grants"] == [source, source]
            assert read[f"{i}/pair"] == [
                ({source: 2 * s}, {source: 2}),
                joint,
                ({source: 2 * s, ca: s, mid: -s}, {ca: 1, mid: 1}),
                final,
            ]
            assert read[f"{i}/held"] == [
                ({source: 2 * s}, {source: 2}),
                ({source: s, first: s}, {source: 1, first: 1}),
                *read[f"{i}/pair"][1:],
            ]
            assert local_words(pair) == local_words(held)
            assert pair["cuts"][0]["panel"] == held["cuts"][1]["panel"]
            assert pair["cuts"][1:] == held["cuts"][2:]
            assert local_words(pair)[str(source)] == "0200"
            edges, credits = decode(pair["cuts"][0]["entries"], roster)
            assert edges == Counter({(source, first): 1, (source, second): 1})
            assert credits == Counter({first: 1, second: 1})
            assert BASE["PRICES"](pair["cuts"][0]["panel"], roster, edges, credits)[
                source
            ] == (1, 1)
            all_edges, all_clocks = decode(local_words(pair), roster)
            assert all_edges == Counter(
                {
                    (source, first): 1,
                    (source, second): 1,
                    (first, ca): 1,
                    (second, mid): 1,
                    (mid, cb): 1,
                }
            )
            assert all_clocks[source] == 0 and all(
                all_clocks[v] == 1 for v in (first, second, mid, ca, cb)
            )
            # The source's outward door is physically slot one. Before emission
            # and after the second issue its holding is one, but its price changes.
            before = {r[1]: r[0] for r in pair["cold"][str(source)][:3]}
            after = {r[1]: r[0] for r in pair["cuts"][-1]["panel"][str(source)][:3]}
            assert roster[str(source)][0][1] == rim[i] and (before[1], after[1]) == (
                3,
                1,
            )
            one = cases[f"{i}/one"]
            assert one["grants"] == [source] and read[f"{i}/one"][-1] == (
                {ca: s},
                {ca: 1},
            )
            for row, allowance in ((one, 1), (pair, 2)):
                assert (
                    sum(task[0] == 0 for task in row["admission"][str(source)])
                    == allowance
                )
            for name, z in (("first", first), ("second", second)):
                v, q = (ca, s) if name == "first" else (cb, -s)
                assert cases[f"{i}/{name}"]["grants"] == [z]
                assert read[f"{i}/{name}"][-1] == ({v: q}, {v: 1})
            assert cases[f"{i}/entries"]["grants"] == [first, second]
            assert (
                read[f"{i}/entries"][-1]
                == read["catchers"][-1]
                == ({ca: s, cb: -s}, {ca: 1, cb: 1})
            )
            for k in (f"{i}/pair", f"{i}/entries", "catchers"):
                row = cases[k]
                panel = row["cuts"][-1]["panel"] if row["cuts"] else row["admission"]
                savings = BASE["terminal_savings"](row["cold"], panel, rim)
                assert savings == [
                    (1, 1, 1) if v in (ca, cb) else (0, 0, 0) for v in rim
                ]
                assert BASE["differential"](savings) == 0
            staggered(cases[f"{i}/one"], later[str(i)], pair, roster, source)
            if not order:
                print(
                    source,
                    "two issues at local credit 0; product savings",
                    s,
                    -s,
                    "retained signed change",
                    2 * s,
                    "outward task price",
                    before[1],
                    "to",
                    after[1],
                )


if __name__ == "__main__":
    main()
