"""Read paid receiver marks, recover complete science flights, and test order and cadence."""

from collections import Counter
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
read_flight = run_path(str(HERE.parent / "read.py"))["read_flight"]


def load(path):
    with gzip.open(path) as f:
        return json.load(f)


def decode(raw, d, science_inlet=15):
    motor, watch = d["motor"], d["watch"]
    chart = d["chart"]
    active = set(d["active"])
    assert (
        watch not in active
        and motor not in active
        and set(chart[motor][0]).isdisjoint(active)
    )
    pages = {u: bytes.fromhex(s) for u, s in raw}
    assert len(pages) == len(raw)
    hand = chart[motor][0].index(watch)
    motor_tape = pages[motor]
    assert len(motor_tape) == d["motor_funds"] == 75
    assert list(motor_tape) == [(hand + n) % 3 for n in range(75)]
    paid = Counter(chart[motor][0][a] for a in motor_tape)
    received = Counter()
    science = {}
    date = 0
    hit = []
    for u, tape in pages.items():
        if u == motor:
            continue
        w = bytearray()
        for a in tape:
            assert 0 <= a < 6
            if a >= 3 and chart[u][1][a - 3] == motor:
                received[u] += 1
                if u == watch:
                    date += 1
            else:
                w.append(a)
                if u == watch:
                    assert a >= 3 and chart[u][1][a - 3] == science_inlet
                    hit.append(date)
        if w:
            science[u] = w.hex()
    assert received == paid and date == 25 and len(hit) <= 1
    if not science:
        assert not hit
        return None
    src, dest, visits = read_flight(science.items(), chart)
    assert src in active and dest not in active and dest != motor
    assert bool(hit) == (dest == watch) and set(visits) <= active
    return src, dest, visits, science, hit


def third_payment(words, chart, watch):
    center = 15
    tape = bytes.fromhex(words[center])
    first = tape[0]
    side = chart[center][0][first]
    if side == watch:
        return None
    assert side in (14, 16)
    neighbor = bytes.fromhex(words[side])
    assert neighbor[0] >= 3 and chart[side][1][neighbor[0] - 3] == center
    if chart[side][0][neighbor[1]] != center:
        return None
    assert tape[1] >= 3 and chart[center][1][tape[1] - 3] == side
    expected = chart[center][0][(first + 1) % 3]
    assert tape[2] < 3 and chart[center][0][tape[2]] == expected
    return side - 15, expected == watch


def audit(level):
    original = load(HERE.parent / f"level{level}.json.gz")
    d = load(HERE / f"level{level}.json.gz")
    n = len(original["sites"])
    assert d["roster"][:n] == original["sites"]
    for new, old in zip(d["chart"][:n], original["chart"], strict=True):
        assert [
            [v if v is not None and v < n else None for v in row] for row in new
        ] == old
    assert d["watch"] == original["sides"][15][0]
    assert d["active"] == list(range(31)) + [original["sides"][i][0] for i in (11, 19)]
    cases = {arm: original["cases"]["4/" + arm] for arm in ("flat", "bid+0")}
    f, o = (cases[a]["grants"] for a in ("flat", "bid+0"))
    assert sum(f) == sum(o) == 776 and f[15] == o[15] == 24
    assert all(
        f[i] == f[30 - i] and o[i] - f[i] == f[30 - i] - o[30 - i] for i in range(31)
    )
    dec = [decode(raw, d) for raw in d["books"]]
    assert dec[d["blank"]] is None
    histograms, returned = {}, {}
    for label, trial in d["arms"].items():
        order, cadence, arm = label.split("/")
        rate = int(cadence)
        idx = (
            list(range(31)) if order == "original" else [15, *range(15), *range(16, 31)]
        )
        srcs = [i for i in idx for _ in range(cases[arm]["grants"][i])]
        hands = original["hands"].copy()
        hist = Counter()
        one_step = []
        third = Counter()
        for shot, (which, at) in enumerate(zip(trial, srcs, strict=True)):
            start, end, visits, words, hit = dec[which]
            assert start == at
            if order == "original":
                old = original["books"][cases[arm]["flights"][shot]]
                assert words == dict(old)
            if start == 15:
                one_step.append(original["chart"][15][0][hands[15]] == d["watch"])
                outcome = third_payment(words, d["chart"], d["watch"])
                if outcome is not None:
                    side, prediction = outcome
                    if rate == 3:
                        assert (hit == [3]) == prediction
                    third[side, prediction] += 1
            for u, (door, k) in visits.items():
                assert door == hands[u]
                hands[u] = (door + k) % 3
            if hit:
                size = sum(k for _, k in visits.values())
                assert hit == [1 + (size - 1) * rate // 3] and (
                    size != 1 or start == 15
                )
                hist[hit[0]] += 1
        assert sum(hist.values()) == 24
        assert all(hands[u] == original["hands"][u] for u in d["active"])
        assert len(one_step) == 24
        if rate == 3:
            assert hist[1] == sum(one_step)
        histograms[order, rate, arm] = hist
        positive_side = 1 if level == 3 else -1
        if order == "original":
            nhits = 0 if level == 3 else 2 + (arm == "bid+0")
            nmiss = 4
        else:
            nhits, nmiss = 1, 5
        assert third == Counter(
            {(positive_side, True): nhits, (-positive_side, False): nmiss}
        )
        returned[order, rate, arm] = third
    assert len(histograms) == 6
    for arm in cases:
        fine = histograms["original", 3, arm]
        coarse = histograms["original", 1, arm]
        regroup = Counter()
        for tick, k in fine.items():
            regroup[1 + (tick - 1) // 3] += k
        assert coarse == regroup
        assert histograms["center_first", 3, arm] != fine
    flat, mixed = (d["arms"][f"center_first/3/{a}"] for a in cases)
    assert flat[:24] == mixed[:24]

    def firsts(order, rate):
        return tuple(histograms[order, rate, arm][1] for arm in cases)

    assert firsts("original", 3) == (6, 7)
    assert firsts("center_first", 3) == (7, 7)
    assert (
        histograms["center_first", 3, "flat"] != histograms["center_first", 3, "bid+0"]
    )
    assert firsts("original", 1) == ((14, 12) if level == 3 else (17, 18))
    return histograms, returned


def audit_replay(results):
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "guide-capture-clock" and deck["rows"] == ["OW-31"]
    cells = [[v["value"] for v in f["values"]] for f in deck["frames"]]

    def show(level, order, rate, slot=None):
        panel = results[level][0]
        h = [panel[order, rate, a] for a in ("flat", "bid+0")]
        return " / ".join(str(q.total() if slot is None else q[slot]) for q in h)

    assert cells[0] == [
        show(3, "original", 3),
        show(3, "original", 3, 1),
        show(202, "original", 3, 1),
    ]
    assert cells[1] == [
        show(3, "center_first", 3, 1),
        show(202, "center_first", 3, 1),
        "24",
    ]
    assert cells[2] == [
        show(3, "original", 1, 1),
        show(202, "original", 1, 1),
        show(202, "original", 1),
    ]

    def fraction(level, side):
        record = results[level][1]["center_first", 3, "flat"]
        return f"{record[side, True]}/{record[side, True] + record[side, False]}"

    assert cells[3] == [
        f"{fraction(3, -1)} and {fraction(3, 1)}",
        f"{fraction(202, -1)} and {fraction(202, 1)}",
        "3",
    ]


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    readings = {level: audit(level) for level in (3, 202)}
    audit_replay(readings)
    for level, (panel, third) in readings.items():
        for k, hist in panel.items():
            print(level, k, dict(sorted(hist.items())))
