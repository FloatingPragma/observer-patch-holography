"""Reconstruct C's live price from two signed coupons, and read its report at observer 2."""

from collections import Counter
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
R = run_path(str(HERE / "read.py"))


def events(words, chart):
    return R["CLOCK"]["books"]({h: "" for h in words}, words, chart)[:2]


def measured(ledger, chart, c):
    e = 2
    _, pairs = events(ledger["assay"], chart)
    offers = sorted(v[1] for u, v in pairs.items() if u[0] == e and v[0] == c)
    outgoing = sorted(u[1] for u in pairs if u[0] == c)
    assert len(pairs) == 9 and len(offers) == 2 and len(outgoing) == 3
    assert Counter(v[0] for u, v in pairs.items() if u[0] == e) == Counter(
        chart[str(e)]["doors"] * 2
    )
    assert Counter(v[0] for u, v in pairs.items() if u[0] == c) == Counter(
        chart[str(c)]["doors"]
    )
    assert offers[0] < outgoing[0] and offers[1] < outgoing[1]
    cost = 1 if outgoing[0] < offers[1] else 2
    words, report = events(ledger["report"], chart)
    assert len(report) == 3 and all(u[0] == c for u in report)
    assert {v[0] for v in report.values()} == set(chart[str(c)]["doors"])
    (receipt,) = [v for v in report.values() if v[0] == e]
    assert bool(words[receipt] // 8 & 16) == (cost == 1)
    return cost


def main():
    actual = R["load"](HERE / "live.json.gz")
    ordinary = R["load"](HERE / "absorbed.json.gz")
    assert actual["14"]["trials"] == actual["18"]["trials"]
    for w, box in actual.items():
        prices = paths = payload_changes = 0
        for mode, arms in box["trials"].items():
            for occ, src in arms.items():
                for h, sequence in src["shots"].items():
                    assert set(map(int, sequence["prices"])) == {0, 24, 48, 72, 96}
                    for ledger in sequence["prices"].values():
                        assert measured(
                            ledger, box["roster"], box["ring"][0]
                        ) == 2 - int(occ)
                        prices += 1
                    old = ordinary[w]["trials"][mode][occ]["shots"][h]["train"]
                    for one, two in zip(sequence["train"], old, strict=True):
                        assert (
                            one["caught"] == two["caught"]
                            and one["loss"] == two["loss"] == 0
                        )
                        one_path = R["M"]["flight"](int(h), one["words"], box["roster"])
                        two_path = R["M"]["flight"](
                            int(h), two["words"], ordinary[w]["roster"]
                        )
                        assert one_path == two_path
                        payload_changes += one["words"] != two["words"]
                        paths += 1
        assert prices == 60 and paths == 1152 and 0 < payload_changes < paths
        print(
            w,
            prices,
            "paid and reported prices",
            paths,
            "identical paths,",
            payload_changes,
            "changed signed science words",
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
