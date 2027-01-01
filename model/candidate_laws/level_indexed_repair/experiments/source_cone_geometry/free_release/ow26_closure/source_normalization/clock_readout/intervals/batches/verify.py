"""Audit the two predictions on the saved books without the native engine."""

from collections import Counter, defaultdict
from gzip import decompress
from hashlib import sha256
from itertools import combinations, pairwise
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
FORECAST = run_path(str(HERE / "forecast.py"))
BOOK = FORECAST["BOOK"]
PRICE = run_path(str(HERE / "price.py"))
measure = PRICE["measure"]


def transfer(panel):
    raw = decompress((HERE / "transfer.json.gz").read_bytes())
    assert sha256(raw).hexdigest() == (
        "df935442b37a1aa8f96ebba871afb82f33b76364a83a8413c94d6e60c0a405f7")
    saved = BOOK["load"](HERE / "transfer.json.gz")
    assert saved.keys() == panel.runs.keys()
    obtained = {}
    count = 0
    for key, series in saved.items():
        obtained[key] = {}
        assert series.keys() == FORECAST["PLANS"].keys()
        for name, stops in FORECAST["PLANS"].items():
            record = series[name]
            tape = panel.check_run(key, stops, record)
            reports = record["marks"]
            assert measure(tape, reports[0]) == panel.bills[key]
            obtained[key][name] = dict(tape=tape.hex(), marks=reports)
            count += sum(map(len, reports))
    assert obtained == FORECAST["forecast"](panel)
    assert FORECAST["digest"](obtained) == (
        "c6447f883c63970fb2a53f6efe0a4876533a56309f782831c8dcd2dc820cd1c4")
    FORECAST["contrast"](obtained)
    return count


def race(panel, key, trips):
    """Trace unbroken receipt-issue chains from W. Do not assign matter identity."""
    events = BOOK["join"](panel.batch(key, 26, 28), panel.ports)
    local = defaultdict(list)
    receipt = {}
    for j, (a, b) in enumerate(events):
        if a >= 0:
            local[a].append(j)
        else:
            local[b].append(j)
            receipt[~a] = j
    w = panel.w
    at_w = local.pop(w)
    assert panel.word(key, 26, 28).hex() == "020003010402"
    relay = {}
    for entries in local.values():
        assert all((events[t][0] < 0) == (m % 2 == 0) for m, t in enumerate(entries))
        relay.update(zip(entries[::2], entries[1::2]))
    seen = set()
    for launch, end, number in ((0, 4, 1), (1, 2, 2), (3, None, None), (5, None, None)):
        j = at_w[launch]
        path = [BOOK["W"]]
        while True:
            assert j not in seen and events[j][0] >= 0
            seen.update((j, receipt[j]))
            v = events[j][1]
            path.append(panel.names[v])
            if receipt[j] not in relay:
                break
            j = relay[receipt[j]]
        if number is None:
            assert v != w
        else:
            assert receipt[j] == at_w[end] and tuple(path) == trips[key, 27, number]
            assert len(path) - 1 == (16 if number == 1 else 2)
    assert seen == set(range(len(events)))


def closed(panel, paths):
    """Check all directed counts, plus the minimal count test through 75."""
    readings = {}
    for key, row in panel.runs.items():
        assert list(map(len, row["edges"])) == list(range(33, 0, -1))
        totals = [0]
        for j in range(1, 76):
            totals.append(totals[-1] + paths[key, j][1:].count(BOOK["W"]))
        readings[key] = totals
        assert 59 - sum(totals[j] for j in (13, 22, 33)) == panel.bills[key]
        for i, line in enumerate(row["edges"]):
            expected = Counter()
            for j, part in enumerate(line, i+1):
                expected.update(pairwise(map(panel.index.__getitem__, paths[key, j])))
                events = BOOK["join"](part, panel.ports)
                assert Counter((a, b) for a, b in events if a >= 0) == expected
                assert sum(d >= 3 for d in panel.word(key, i, j)) == totals[j]-totals[i]
    for i, j in combinations(range(1, 76), 2):
        test = {}
        for key, t in readings.items():
            if test.setdefault((t[i], t[j]), panel.bills[key]) != panel.bills[key]:
                break
        else:
            raise AssertionError((i, j))


def originals(panel):
    earlier = BOOK["load"](HERE.parent / "paired.json.gz")[str(BOOK["C"])]
    old = {}
    for label, stops in BOOK["TRIALS"]:
        score = Counter()
        for key, row in panel.runs.items():
            if label == "single":
                assert panel.predict(key, stops) == row[label]
                for r, v in zip(row[label], earlier[key], strict=True):
                    assert r == v[:len(r)]
                reports = row[label][0]
                tape = b"".join(panel.word(key, i, j) for i, j in BOOK["interval"](stops))
            else:
                tape = panel.check_run(key, stops, row[label])
                reports = row[label]["marks"][0]
            assert measure(tape, reports) == panel.bills[key]
            pair = reports[16]-reports[0], reports[30]-reports[16]
            if label == "single":
                assert old.setdefault(pair, panel.bills[key]) == panel.bills[key]
            score["outside" if pair not in old else
                  "right" if old[pair] == panel.bills[key] else "wrong"] += 1
        assert (score["right"], score["wrong"], score["outside"]) == {
            "single": (15, 0, 0), "three": (3, 4, 8), "together": (2, 3, 10)
        }[label]


def check():
    panel = BOOK["Panel"]()
    lab = run_path(str(HERE.parent / "compare.py"))
    trips = lab["observed"]()
    closed(panel, lab["FORECAST"]["predict"]())
    originals(panel)
    reference = panel.batch("blank", 26, 28)
    for key in panel.runs:
        assert panel.batch(key, 26, 28) == reference
        race(panel, key, trips)
    assert transfer(panel) == 3115
    return PRICE["check"](panel)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    print(check())
