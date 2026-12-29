"""Read the gate, local bids, completed turns and jointly redeemable exterior work."""

from collections import Counter, defaultdict
from copy import deepcopy
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
P = run_path(str(HERE.parent / "read.py"))
S, E, PREP, load = (P[k] for k in ("SEPARATE", "EARLIER", "PREP", "load"))
C, W, R = 389, 387, 390
TURNS = {
    138: 2,
    143: 1,
    155: 1,
    387: 2,
    389: 3,
    390: 3,
    403: 1,
    406: 1,
    410: 1,
    412: 2,
    415: 1,
}
ARMS = ("none", "near", "far", "original")
BUYERS = (C, W, R)
INPUTS = {
    "none": [],
    "near": [C],
    "far": [R],
    "double": [C, R],
    "original": [C, R],
    "at_arrival": [C, R],
    "after_first_job": [C, R],
}


def purchase(b, row, homes, turns=1):
    paid, grants = S["events"](b, row)
    S["minimum"](row["actions"])
    expected = Counter({(u, v): turns for u in homes for v in b.chart[u][0]})
    assert Counter(paid) == expected
    assert [u for u, v in paid] == [u for u in homes for _ in range(3 * turns)]
    return Counter(grants), Counter(paid)


def prefix(b, row, arm, source):
    # The opening stock is independently reconstructed before the gate.
    # Each free issue and intake is re-derived, without reading simulator state.
    active = Counter({u: h - 1 for u, h in b.stock.items() if h > 1})
    raw = defaultdict(bytearray)
    added = []
    for lane in (1, 0):
        P["receipts"](b, active, lane, raw)
        if (arm, lane) in (("at_arrival", 1), ("after_first_job", 0)):
            assert (lane == 1 and list(raw[R]) == [5]) or (
                lane == 0 and list(raw[R]) == [5, 0]
            )
            added.append([R, b.dates[R]])
            active[R] += 1
    assert added == row["delayed"] == source["extra"]
    E["BASE"]["match"](raw, row["prefix"])
    assert all(source["books"][str(u)].startswith(w.hex()) for u, w in raw.items() if w)
    b.stock = {u: 1 + active[u] for u in b.chart}
    word = raw[C]
    assert word.count(3) == word.count(5) == 1 and word[-1] == 5
    window = word[word.index(3) + 1 : -1]
    assert list(window) in ([], [4])
    return Counter(
        (u, b.chart[u][0][d]) for u, w in raw.items() for d in w if d < 3
    ), len(window)


def check(raw, label, setting, original, joined, common, source, exterior):
    arm = "original" if label == "one_short" else label
    stored = source[f"{setting}/1/{arm}"]
    b = deepcopy(joined if arm == "original" else original)
    assert raw["admissions"] == stored.get("admissions", [])
    for u, date in raw["admissions"]:
        b.fund(u, [u, date])
    assert raw["clock"] == stored["prepaid"]["clock_grant"]
    b.fund(412, raw["clock"])
    early = Counter(INPUTS[arm])
    if arm in ("at_arrival", "after_first_job"):
        early.subtract([R])
    assert all(b.stock[u] == common.stock[u] + early[u] for u in b.chart)
    assert b.doors == common.doors and b.stock[138] >= 2 and b.stock[412] >= 3
    assert b.chart[C][1] == [138, R, 412]
    pay, window = prefix(b, raw, arm, stored["prepaid"])
    prices = []
    advance = Counter()
    for u, job in zip(BUYERS, raw["buyers"], strict=True):
        predicted = max(0, 4 - b.stock[u])
        cost, done = purchase(b, job, [u])
        assert cost.total() == predicted
        prices.append(cost.total())
        advance.update(cost)
        pay.update(done)
    extra, funds = S["events"](b, raw["close"])
    pay.update(extra)
    advance.update(funds)
    expected = Counter({(u, v): n for u, n in TURNS.items() for v in b.chart[u][0]})
    assert pay == expected and pay.total() == 54 and b.doors == common.doors
    dose = Counter(INPUTS[arm])
    for u, t in TURNS.items():
        balance = 3 * t - sum(TURNS.get(v, 0) for v in b.chart[u][0])
        assert advance[u] == balance - dose[u] - int(label == "one_short" and u == 138)
    assert set(advance) <= set(TURNS)
    flux = Counter(v for u, v in pay.elements() if v in exterior)
    assert flux.total() == 17
    for u, h in b.stock.items():
        assert h == common.stock[u] + flux[u] - int(label == "one_short" and u == 138)
    if label == "one_short":
        before, _ = purchase(deepcopy(b), raw["short_price"], [138])
        b.fund(138, raw["refill"])
        advance.update([138])
        after, _ = purchase(deepcopy(b), raw["repaired_price"], [138])
        assert (before.total(), after.total()) == (3, 2)
    exterior_bid, _ = purchase(b, raw["redeem"], exterior, 2)
    return window, tuple(prices), advance.total(), exterior_bid.total()


def audit():
    notes = load(PREP.parents[1] / "books.json.gz")
    chart = {int(u): v for u, v in notes["chart"].items()}
    starts = E["openings"](chart, notes["sink"])
    separation, source = (
        load(PREP / "books.json.gz"),
        load(HERE.parent / "books.json.gz"),
    )
    panels = load(HERE / "books.json.gz")
    assert set(panels) == set(starts) == {"bypass", "issue"}
    assert W not in chart[C][0] and R in chart[C][0] and R in chart[W][0]
    exterior = sorted({v for u in TURNS for v in chart[u][0] if v not in TURNS})
    assert len(exterior) == 10
    results = {}
    for setting, original in starts.items():
        joined = deepcopy(original)
        prev = separation[f"{setting}/1/pair"]
        for leg in (prev["prep"], prev["split"], prev["restored"]["close"]):
            S["events"](joined, leg)
        common = deepcopy(original)
        blank = source[f"{setting}/1/none"]
        for u, date in blank["admissions"]:
            common.fund(u, [u, date])
        common.fund(412, blank["prepaid"]["clock_grant"])
        reference, _ = purchase(
            deepcopy(common), panels[setting]["reference"], exterior, 2
        )
        arms = set(ARMS) | {"double"}
        if setting == "bypass":
            arms |= {"at_arrival", "after_first_job", "one_short"}
        assert set(panels[setting]) == arms | {"reference"}
        table = {}
        for arm in sorted(arms):
            table[arm] = check(
                panels[setting][arm],
                arm,
                setting,
                original,
                joined,
                common,
                source,
                exterior,
            )
            w, price, gross, exterior_bid = table[arm]
            assert gross == 17 - len(INPUTS["original" if arm == "one_short" else arm])
            assert reference.total() == 58 and reference.total() - exterior_bid == 17
        assert table["double"] == table["original"]
        cols = list(zip(*(table[a][1] for a in ARMS), strict=True))
        if setting == "bypass":
            assert cols == [(1, 1, 1, 0), (3, 2, 2, 2), (1, 1, 1, 1)]
            assert table["original"] == table["at_arrival"] == table["one_short"]
            assert table["after_first_job"] == (0, (1, 2, 0), 15, 41)
            assert [table[a][0] for a in ARMS] == [0, 0, 0, 1]
        else:
            assert cols == [(1, 1, 1, 1), (3, 3, 2, 2), (1, 1, 1, 1)]
            assert all(row[0] == 0 for row in table.values())
        results[setting] = table
    frames = json.loads((HERE / "replay.json").read_text())
    assert frames["id"] == "pair-return-job-price" and frames["rows"] == [
        "OW-16",
        "OW-31",
    ]
    cells = [[v["value"] for v in f["values"]] for f in frames["frames"]]

    def display(xs):
        return " / ".join(str(x) for x in xs)

    def connected(prices):
        blank, near, far, pair = prices
        return pair - near - far + blank

    direct = results["bypass"]
    first, second, _ = zip(*(direct[a][1] for a in ARMS), strict=True)
    differences = [
        format(connected(x), "+d").replace("-", "−") for x in (first, second)
    ]
    assert cells[0] == [display(first), display(second), display(differences)]
    early = direct["at_arrival"][1]
    late = direct["after_first_job"][1]
    assert cells[1] == [display(early), display(late), display((sum(early), sum(late)))]
    gross = [direct[a][2] for a in ARMS]
    bid = direct["original"][3]
    assert cells[2] == [
        display(gross),
        display((reference.total(), bid)),
        display(reference.total() - bid - price for price in gross),
    ]
    return results


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    answers = audit()
    for setting, records in answers.items():
        print(setting, records)
