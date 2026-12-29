"""Read the common gate on 389's local clock and check the native offer and intake order."""

from collections import Counter, defaultdict
from copy import deepcopy
from pathlib import Path
from runpy import run_path
import json

HERE = Path(__file__).resolve().parent
PREP = (
    HERE.parents[1]
    / "experiments/particle_identification/pair_capture_work/central_source/recurring/separation_work"
)
SEPARATE = run_path(str(PREP / "read.py"))
load, EARLIER = SEPARATE["load"], SEPARATE["EARLIER"]
C, R = 389, 390


def receipts(b, active, lane, raw):
    arriving = defaultdict(list)
    for u in sorted(list(active)):
        if u % 2 != lane:
            continue
        count = min(3, active[u])
        active[u] -= count
        if not active[u]:
            del active[u]
        for _ in range(count):
            d = b.doors[u]
            v = b.chart[u][0][d]
            b.doors[u] = (d + 1) % 3
            b.dates[u] += 1
            raw[u].append(d)
            if v != b.sink:
                arriving[v].append(b.chart[v][1].index(u))
    for v, slots in arriving.items():
        active[v] += len(slots)
        b.dates[v] += len(slots)
        raw[v].extend(3 + k for k in sorted(slots))


def wire(b, row, arm, first, C, B):
    active = Counter({u: n - 1 for u, n in b.stock.items() if n > 1})
    raw = defaultdict(bytearray)
    assert row["opening"] == {"C": b.dates[C], "B": b.dates[B]}
    should_grant = bool(row["extra"])
    assert should_grant == (
        arm in ("near_first", "far_first", "at_arrival", "after_first_job")
    )

    def dose():
        nonlocal should_grant
        check = {str(u): w.hex() for u, w in raw.items() if w}
        assert check == row["prior"]
        u, mark = row["extra"][0]
        assert u == (C if arm == "far_first" else B) and mark == b.dates[u]
        active[u] += 1
        should_grant = False

    if not should_grant:
        assert row["prior"] is None
    lane = first
    while active or should_grant:
        if not active:
            assert should_grant and arm in ("near_first", "far_first")
            # The two empty half-visits at clearance return to the next lane.
            dose()
        receipts(b, active, lane, raw)
        lane = 1 - lane
        if should_grant and arm in ("at_arrival", "after_first_job"):
            entries = raw.get(B, ())
            hit = (
                any(x >= 3 for x in entries)
                if arm == "at_arrival"
                else any(x < 3 for x in entries)
            )
            if hit:
                dose()
    EARLIER["BASE"]["match"](raw, row["books"])
    return raw


def scores(raw, chart):
    words = raw[C]
    mark = 3 + chart[C][1].index(138)
    incoming = 3 + chart[C][1].index(390)
    start = words.index(mark) + 1
    # Identical, named outgoing doors in all arms. Locally find both
    # closing events independently; no simultaneity or time unit is assumed.
    ends = [words.index(chart[C][0].index(v), start) for v in (390, 412)]
    values = tuple(words[start:j].count(incoming) for j in ends)
    return values


def totals(raw):
    return {u: Counter(w) for u, w in raw.items() if w}


def audit():
    old = load(PREP.parents[1] / "books.json.gz")
    chart = {int(u): v for u, v in old["chart"].items()}
    source = load(PREP / "books.json.gz")
    measured = load(HERE / "books.json.gz")
    banks = EARLIER["openings"](chart, old["sink"])
    expected_keys = set()
    result = {}
    for setting, original in banks.items():
        for d in (1, 2, 3):
            path = SEPARATE["PATH"][: d + 1]
            B = path[-1]
            earlier = source[f"{setting}/{d}/pair"]
            bound = deepcopy(original)
            for leg in (
                earlier["prep"],
                earlier["split"],
                earlier["restored"]["close"],
            ):
                SEPARATE["events"](bound, leg)
            assert bound.doors == original.doors
            assert bound.stock[C] == bound.stock[B] == 2
            background = Counter(
                {u: n - 1 for u, n in bound.stock.items() if u not in (C, B) and n > 1}
            )
            cases = [
                "original",
                "double",
                "none",
                "near",
                "far",
                "near_first",
                "far_first",
            ]
            if (setting, d) == ("bypass", 1):
                cases += ["at_arrival", "after_first_job"]
            traces = {}
            windows = {}
            clocked = {}
            for arm in cases:
                key = f"{setting}/{d}/{arm}"
                expected_keys.add(key)
                row = measured[key]
                if arm == "original":
                    b = deepcopy(bound)
                else:
                    b = deepcopy(original)
                    added = []
                    for u, mark in row["admissions"]:
                        b.fund(u, [u, mark])
                        added.append(u)
                    sources = {
                        "double": [C, B],
                        "near": [C],
                        "far": [B],
                        "near_first": [C],
                        "far_first": [B],
                        "at_arrival": [C],
                        "after_first_job": [C],
                        "none": [],
                    }
                    assert Counter(added) == background + Counter(sources[arm])
                    if arm == "double":
                        assert b.stock == bound.stock and b.doors == bound.doors
                clock_source = deepcopy(b)
                record = row["prepaid"]
                assert record["clock_grant"][0] == 412
                clock_source.fund(412, record["clock_grant"])
                # The two clock payers already have all necessary funding
                # before science starts, regardless of any further arrivals.
                assert clock_source.stock[138] >= 2 and clock_source.stock[412] >= 3
                assert chart[138][0][b.doors[138]] == C
                assert chart[412][0][(b.doors[412] + 1) % 3] == C
                assert chart[R][0][(b.doors[R] + 1) % 3] == C
                incoming = 0
                for u in chart[R][0]:
                    assert u % 2 == 1
                    for k in range(min(3, clock_source.stock[u] - 1)):
                        incoming += int(chart[u][0][(b.doors[u] + k) % 3] == R)
                available = (
                    clock_source.stock[R] - 1 + incoming + int(arm == "at_arrival")
                )
                forecast = int(available >= 2)
                t = wire(clock_source, record, arm, 1, C, B)
                clocked[arm] = t
                words = t[C]
                start = words.index(3) + 1
                end = words.index(5, start)
                assert list(words[start:end]) == ([4] if forecast else [])
                windows[arm] = forecast
                traces[arm] = wire(b, row, arm, 1, C, B)
            ref = traces["original"]
            assert traces["double"] == ref
            # The serial orders collect the same directed counts, including
            # every donor and every individual receiving/collection door.
            for arm in ("near_first", "far_first", "at_arrival", "after_first_job"):
                if arm in traces:
                    assert totals(traces[arm]) == totals(ref)
            read = {arm: scores(t, chart) for arm, t in traces.items()}
            fast = [read[a][0] for a in ("none", "near", "far", "original")]
            assert fast == [0, 0, 0, int((setting, d) == ("bypass", 1))]
            assert read["near_first"][0] == read["far_first"][0] == 0
            if (setting, d) == ("bypass", 1):
                assert traces["at_arrival"] == ref
                assert read["original"] == read["at_arrival"] == (1, 1)
                assert read["after_first_job"] == (1, 0)
                assert (
                    sum(
                        ref.get(u) != traces["after_first_job"].get(u)
                        for u in set(ref) | set(traces["after_first_job"])
                    )
                    == 6
                )
                assert list(ref[R][:3]) == [5, 0, 1]
            assert clocked["original"] == clocked["double"]
            assert [windows[a] for a in ("none", "near", "far", "original")] == fast
            assert windows["near_first"] == windows["far_first"] == 0
            for a in ("near_first", "far_first"):
                assert totals(clocked[a]) == totals(clocked["original"])
            if "at_arrival" in windows:
                assert windows["at_arrival"] == 1 and windows["after_first_job"] == 0
                assert clocked["at_arrival"] == clocked["original"]
                assert totals(clocked["after_first_job"]) == totals(clocked["original"])
            result[setting, d] = (read, windows)
    assert set(measured) == expected_keys
    read, window = result["bypass", 1]
    deck = json.loads((HERE / "replay.json").read_text())
    assert deck["id"] == "pair-release-return" and deck["rows"] == ["OW-16", "OW-31"]
    values = [[z["value"] for z in f["values"]] for f in deck["frames"]]

    def pair(x, y):
        return f"{x} / {y}"

    prefix = "bypass/1/"

    def local_date(which):
        return measured[prefix + which]["prepaid"]["extra"][0][1]

    delay = local_date("after_first_job") - local_date("at_arrival")
    early, late = "at_arrival", "after_first_job"
    assert values[0] == [
        " / ".join(str(window[k]) for k in ("none", "near", "far")),
        str(window["original"]),
        str(window["near_first"]),
    ]
    assert values[1] == [f"{delay} entry", pair(window[early], window[late]), "0"]
    first = measured[prefix + "original"]["books"]
    after = measured[prefix + late]["books"]
    changes = sum(first.get(u) != after.get(u) for u in first.keys() | after.keys())
    assert values[2] == [
        pair(read[early][0], read[late][0]),
        pair(read[early][1], read[late][1]),
        str(changes),
    ]
    return result


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    for key, panel in audit().items():
        print(key, panel)
