"""Read the radar distances from local signed notebooks before using the survey map."""

from collections import defaultdict, deque
from itertools import groupby
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
LIVE = run_path(str(HERE.parent / "read.py"))
load = LIVE["load"]


def order_and_pairs(record, chart):
    pages = {int(h): bytes.fromhex(tape) for h, tape in record["words"].items()}
    sent, landed = defaultdict(list), defaultdict(list)
    for h, tape in pages.items():
        for j, b in enumerate(tape):
            door = b % 8
            assert door < 6
            if door < 3:
                v = chart[h][0][door]
                if v in chart:
                    sent[h, v].append((h, j))
            else:
                landed[chart[h][1][door - 3], h].append((h, j))
    assert sent.keys() == landed.keys()
    pairs = {}
    for contact, src in sent.items():
        for a, b in zip(src, landed[contact], strict=True):
            assert pages[a[0]][a[1]] // 8 == pages[b[0]][b[1]] // 8
            pairs[b] = a
    return pages, pairs


def first(tape, mask, incoming):
    return next(
        (j for j, b in enumerate(tape) if bool(b & mask) and (b % 8 >= 3) == incoming),
        None,
    )


def ancestry(pages, pairs, receipt, source, mask):
    # Follow the first available marked receipt back to its signed issue.
    # Every owner except the local origin must have received the bit first.
    route = [receipt[0]]
    while route[-1] != source:
        h, j = pairs[receipt]
        route.append(h)
        if h != source:
            i = first(pages[h][:j], mask, True)
            assert i is not None and h not in route[:-1]
            receipt = h, i
    return route[::-1]


def read(record, chart):
    pages, pairs = order_and_pairs(record, chart)
    h, t = record["caller"], record["mirror"]
    tape = pages[h]
    emit = first(tape, 8, False)
    assert emit is not None
    returned = first(tape, 16, True)
    live = [3 + i for i, v in enumerate(chart[h][1]) if v in chart]
    pilot = live[-1]
    if returned is None:
        if record["mode"] == "mute":
            assert sum(b % 8 == pilot for b in tape[emit:]) == 8
            assert not any(b & 16 for tape in pages.values() for b in tape)
        return None
    at = first(pages[t], 8, True)
    answer = first(pages[t], 16, False)
    assert at is not None and at < answer
    assert emit < returned
    legs = (
        ancestry(pages, pairs, (t, at), h, 8),
        ancestry(pages, pairs, (h, returned), t, 16),
    )
    ticks = 1 + sum(b % 8 == pilot for b in tape[emit:returned])
    unsigned_credits = 1 + sum(b % 8 >= 3 for b in tape[emit:returned])
    if record["mode"] != "scarce":
        # Every observed tick consists of a full outward sweep and the
        # priority-ordered receipts from the enrolled working neighbours.
        samples = [
            list(group)
            for _, group in groupby((b % 8 for b in tape[emit:]), key=lambda x: x < 3)
        ]
        assert len(samples) == 2 * ticks
        assert all(sorted(group) == [0, 1, 2] for group in samples[::2])
        assert all(group == live for group in samples[1::2])
        assert sum(b % 8 < 3 for b in pages[t][at:answer]) // 3 == (
            record["mode"] == "wait"
        )
    return ticks, unsigned_credits, legs


def distances(chart, source):
    dist = {source: 0}
    q = deque(dist)
    while q:
        h = q.popleft()
        for n in chart[h][0]:
            if n in chart and n not in dist:
                dist[n] = dist[h] + 1
                q.append(n)
    return dist


def main():
    panel = load(HERE.parents[3] / "late.json.gz")["2"]
    chart = {int(h): row for h, row in panel["chart"].items()}
    source = panel["target"]
    expected = distances(chart, source)
    raw = load(HERE / "pulses.json.gz")
    assert {int(h): v for h, v in raw["grants"].items()} == {
        h: 24 for h, n in expected.items() if n <= 6
    }
    shot_count = 0
    credit_errors = 0
    radii = {}
    for name, row in raw["trials"].items():
        q = int(name.split(":")[-1])
        actual, _ = LIVE["LAB"]["flight"](row["flight"], q, chart, panel["sink"])
        series = []
        for i, cut in enumerate(row["cuts"]):
            short, _ = LIVE["LAB"]["flight"](cut["prefix"], q, chart, panel["sink"])
            assert short == actual[:i]
            h = cut["site"]
            assert h == (actual[i - 1][2] if i else q)
            assert [(p["caller"], p["mirror"]) for p in cut["pulses"]] == (
                [(source, h), (h, source)] if h != source else []
            )
            observed = 0
            for pulse in cut["pulses"]:
                observed, credits, legs = read(pulse, chart)
                assert observed == expected[h]
                assert all(len(leg) - 1 == observed for leg in legs)
                shot_count += 1
                credit_errors += (credits + 2) // 3 != observed
            series.append(observed)
        radii[name] = series
        print(name, series)
    controls = {}
    for p in raw["controls"]:
        reading = read(p, chart)
        controls[p["caller"], p["mirror"], p["mode"]] = (
            None if reading is None else reading[0]
        )
    for u, v in ((276, 283), (283, 276), (276, 258), (258, 276)):
        assert controls[u, v, "on"] == expected[v if u == 276 else u]
        assert (
            controls[u, v, "wait"] == controls[u, v, "on"] + 1
            and controls[u, v, "mute"] is None
        )
    assert controls[276, 258, "scarce"] == 1 and controls[258, 276, "scarce"] is None
    print(
        shot_count,
        "directed measurements, naive three-credit estimate fails",
        credit_errors,
        "times. Scarce distant case:",
        controls[276, 258, "scarce"],
        controls[258, 276, "scarce"],
    )
    return radii


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
