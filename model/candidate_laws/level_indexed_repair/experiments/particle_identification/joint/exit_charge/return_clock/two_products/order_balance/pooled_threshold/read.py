"""Check the common paid threshold from both ends of every archived ticket."""

from collections import Counter
from fractions import Fraction as F
from pathlib import Path
import runpy

HERE = Path(__file__).resolve().parent
PRIOR = runpy.run_path(str(HERE.parent / "read.py"))
load, decode = PRIOR["BASE"]["load"], PRIOR["decode"]
BASIC = {"", "1", "2", "3", "4", "14", "41", "23", "32", "13", "24"}


def assert_paid(report, roster, u, v):
    code, words = report
    assert code == 0 and set(words) == {str(u), str(v)}
    assert decode(words, roster) == (Counter({(u, v): 1}), Counter({v: 1}))


def science_hits(stages, roster, catches):
    hits = set()
    for cuts in stages:
        for words in cuts:
            transfers, _ = decode(words, roster)
            for (u, v), count in transfers.items():
                if v in catches:
                    assert v not in hits and count == 1
                    hits.add(v)
                assert u not in catches
    return {str(i) for i, u in enumerate(catches, 1) if u in hits}


def compare(group, original, catches, paths, meter, witness):
    roster, cases = group["roster"], group["cases"]
    full = {
        name: [
            [cut["entries"] for cut in stage["cuts"]]
            for stage in original["cases"][name]
        ]
        for name in ("AB", "BA")
    }
    expected = {
        "AB": full["AB"],
        "BA": full["BA"],
        "fresh-A": full["AB"][:1],
        "fresh-B": full["AB"][1:],
    }
    placements = {
        "standards": "1234",
        "std-highs": "23",
        "std-low1": "1",
        "std-low4": "4",
    }
    assert set(cases) == set(expected) | set(placements) | {"dark", "fresh-off"}
    for name, row in cases.items():
        assert row["science"] == expected.get(name, [])
        observed = science_hits(row["science"], roster, catches)
        if name in expected:
            assert observed == set({"fresh-A": "23", "fresh-B": "14"}.get(name, "1234"))
        else:
            observed = set(placements.get(name, ""))
        menu = BASIC.copy()
        if name.startswith("fresh-") or name == "dark":
            menu.update(("142", "143"))
        if name.startswith("std-") or name == "dark":
            menu.add("1234")
        assert set(row["queries"]) == menu
        for key, trial in row["queries"].items():
            incoming = []
            for i, leg in zip(key, trial["routes"], strict=True):
                route = paths[i]
                for (u, v), report in zip(zip(route, route[1:]), leg, strict=True):
                    if i in observed:
                        assert_paid(report, roster, u, v)
                    else:
                        assert report == [8, {}]
                if i in observed:
                    incoming.append(route[-2])
            # These actual local receipts precede the common receiver's first issue.
            assert len(incoming) <= 2 and len(incoming) == len(set(incoming))
            bill = trial["task"]
            assert bill[:-1] == [[8, {}]] * (2 - len(incoming))
            assert_paid(bill[-1], roster, meter, witness)
            assert bytes.fromhex(bill[-1][1][str(meter)]) == bytes([0])
    for key in ("142", "143"):
        for kind, price in (
            ("fresh-A", 1),
            ("fresh-B", 0),
            ("fresh-off", 2),
            ("dark", 2),
        ):
            assert len(cases[kind]["queries"][key]["task"]) - 1 == price
    for kind, price in (
        ("std-low1", 1),
        ("std-low4", 1),
        ("std-highs", 0),
        ("dark", 2),
    ):
        assert len(cases[kind]["queries"]["1234"]["task"]) - 1 == price


def sharpness():
    # T=1+epsilon. Both banks reproduce the measured threshold with positive
    # constant gains for arbitrarily small positive epsilon, i.e. H/L tends to four.
    for eps in (F(1, 4), F(1, 100), F(1, 10000)):
        threshold = 1 + eps
        g = {"1": F(1), "2": threshold / 2, "3": threshold / 2, "4": F(1)}
        high, low = 2 / threshold, threshold / 2
        science = {i: gain * (high if i in "23" else low) for i, gain in g.items()}
        for signals in (g, science):
            for i, signal in signals.items():
                assert signal < threshold <= signal + 1
                assert all(threshold <= signal + signals[j] for j in signals if j != i)
            assert 1 < threshold <= 2
        assert high / low == 4 / threshold**2 < 4


def main():
    data = load(HERE / "books.json.gz")
    archive = load(HERE.parent / "books.json.gz")
    paths, meter, witness = data["paths"], data["meter"], data["witness"]
    catches = data["query_grants"]
    assert catches == archive["rim"][1:5] == [paths[str(i)][0] for i in range(1, 5)]
    assert (meter, witness) == (33360908, 32674323)
    assert all(p[-1] == meter and len(p) == len(set(p)) for p in paths.values())
    assert paths["1"][-4:] == paths["2"][-4:] and paths["3"][-3:] == paths["4"][-3:]
    assert set(paths["1"] + paths["2"]) & set(paths["3"] + paths["4"]) == {meter}
    assert len(data["groups"]) == len(archive["groups"]) == 2
    for group, original in zip(data["groups"], archive["groups"], strict=True):
        compare(group, original, catches, paths, meter, witness)
    sharpness()
    print("All original science cuts match. Extra grants on either fixed aperture:")
    print(
        "blank 2; one high 1; two lows 0. Each low standard fails; both high-path standards pay."
    )
    print(
        "Conditional stopping-energy ratio <2 for matched arm gains, <4 for calibrated fixed path gains."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
