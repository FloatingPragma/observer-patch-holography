"""Classify a single unknown simultaneous pair using only the catchers' bills."""

from collections import Counter
from functools import lru_cache
from itertools import combinations
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
F = run_path(str(HERE / "forecast.py"))


def reading(shot):
    """The caller need only provide early attempts and late three-job completion prices."""
    hits = tuple(int(st == 0) for st in shot["early"])
    prices = tuple(turn.count(8) for turn in shot["late"])
    assert len(hits) == len(prices) == 6
    for st, turn in zip(shot["early"], shot["late"], strict=True):
        assert st in (0, 8) and set(turn) <= {8, 0}
        assert turn.count(0) + (st == 0) == 3 and turn[-1] == 0
    return hits, prices


@lru_cache
def classifier():
    table = {v: p for p, v in F["catalogue"]().items()}
    assert len(table) == 21
    return table


def classify(shot):
    return classifier().get(reading(shot))


def physical_chart():
    data = json.loads(
        gzip.decompress((HERE.parent.parent / "books.json.gz").read_bytes())
    )
    sites = data["sites"]
    return [
        [
            tuple(sites.index(u) if u in sites else -1 for u in order)
            for order in data["chart"][str(site)]
        ]
        for site in sites
    ]


def signed(page, chart):
    sent, got = Counter(), Counter()
    motions = [([], []) for _ in chart]
    for key, value in page.items():
        i = int(key)
        for word in bytes.fromhex(value):
            assert 0 <= word < 6
            if word < 3:
                j = chart[i][0][word]
                sent[i, j] += 1
                motions[i][0].append(j)
            else:
                j = chart[i][1][word - 3]
                got[j, i] += 1
                motions[i][1].append(j)
    assert sent == got
    return motions


def check_shot(shot, chart):
    hits, bills = reading(shot)
    first, early, flight, late = [signed(p, chart) for p in shot["windows"]]
    for i, (hit, turn, bill) in enumerate(zip(hits, shot["late"], bills, strict=True)):
        rim = 6 + i
        assert not first[rim][0] and not flight[rim][0]
        balance = 1 + len(first[rim][1])
        assert int(balance >= 2) == hit
        first_job = early[rim][0]
        assert len(first_job) == hit and all(payee >= 12 for payee in first_job)
        balance += len(flight[rim][1]) - hit
        assert not early[rim][1] and not late[rim][1]
        for st in turn:
            assert st == (0 if balance >= 2 else 8)
            balance += 1 if st == 8 else -1
        assert balance == 1
        assert set(first_job + late[rim][0]) == set(chart[rim][0])
        assert len(first_job) + len(late[rim][0]) == 3
        assert bill == 3 - len(first[rim][1]) - len(flight[rim][1])


def audit():
    archive = json.loads(gzip.decompress((HERE / "books.json.gz").read_bytes()))
    chart = physical_chart()
    ring = tuple(range(6))
    for i in ring:
        assert chart[i][0] == ((i + 1) % 6, i + 6, (i - 1) % 6)

    def commissioning(panel):
        commissioned = signed(panel["flight"], chart)
        paid = signed(panel["payment"], chart)
        for i in ring:
            assert commissioned[i + 6][1] == [i] and paid[i][1] == [i + 6]
        return tuple((chart[i][0].index(commissioned[i][0][-1]) + 1) % 3 for i in ring)

    assert commissioning(archive["commission"]) == F["HANDS"][F["TARGET"]]
    measured = {}
    for case in archive["cases"]:
        pair, mode, shot = tuple(case["release"]), case["protocol"], case["shot"]
        check_shot(shot, chart)
        measured[mode, pair] = reading(shot)
        expected, _ = F["predict"](F["HANDS"][F["TARGET"]], pair, intervention=mode)
        assert reading(shot) == expected
        assert sum(expected[1]) == 12 - len(pair)
        if mode == "early":
            assert classify(shot) == (pair if len(pair) == 2 else None)
    assert len(measured) == 70
    full = F["catalogue"]()
    assert len({v[0] for v in full.values()}) == len({v[1] for v in full.values()}) == 8
    by_cut = {p: (tuple(e[i] for i in (0, 1, 2, 4)), q) for p, (e, q) in full.items()}
    assert len(set(by_cut.values())) == 21
    assert all(
        len({(tuple(e[i] for i in sites), b) for e, b in full.values()}) < 21
        for sites in combinations(ring, 3)
    )
    other = archive["other"]
    assert commissioning(other["commission"]) == F["HANDS"][26]
    check_shot(other["shot"], chart)
    assert (
        reading(other["shot"]) == F["predict"](F["HANDS"][26], (0, 0))[0] == full[0, 1]
    )
    assert measured["early", (0, 0)][1] == measured["early", (0, 1)][1]
    assert measured["early", (0, 0)][0] != measured["early", (0, 1)][0]
    for mode in ("lateMeter", "lateSource"):
        assert len({measured[mode, p] for p in F["PAIRS"]}) == 8
    assert measured["lateSource", (0, 3)] == measured["early", (3, 5)]
    histogram, simple = F["design"]()
    assert sum(histogram.values()) == 320 and histogram[21] == 1 and simple == [15, 15]
    print("21 single-shot pairs identified. Either reading alone gives 8 classes.")
    print("A late (0,3) gives exactly the reading of an on-time (3,5).")
    return measured


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    audit()
