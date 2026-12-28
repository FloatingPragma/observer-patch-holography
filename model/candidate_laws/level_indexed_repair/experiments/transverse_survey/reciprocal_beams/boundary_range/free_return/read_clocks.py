"""Decode two remote count totals and one witnessed paid turn from 47's local books."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from itertools import combinations
from pathlib import Path
import json
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from source_records import after_source, book, load, source_archive  # noqa: E402
from read_beams import incidence  # noqa: E402


def inspect_task(start, raw, early):
    events, _, _, sent, got, _, _ = incidence(start, book(raw))
    assert sent.keys() == got.keys()
    assert Counter(t[0] for t in sent) == {47: 9, 13: 3, 26: 3}
    local = [row for row in events if row[0] == 26]
    marks = [r for r in local if r[3] >= 3 and r[4][0] == 13]
    work = [r for r in local if r[3] < 3]
    assert len(marks) == 1 and len(work) == 3
    assert all((r[1] < marks[0][1]) == early for r in work)
    assert [r[4][0] for r in local if r[3] >= 3].count(47) == 3
    returned = [events[got[r[4]]] for r in work]
    assert {r[0] for r in returned} == set(start[26]["near"])
    (witness,) = [r for r in returned if r[0] == 47]
    return dict(
        workTicket=witness[4],
        earned=events[sent[witness[4]]][:3],
        marker=marks[0][:3],
        returned=witness[:3],
        beforeMarker=int(early),
    )


def analyze():
    data = load(HERE / "held-books.json.gz")
    controls = load(HERE / "work-books.json.gz")
    source = source_archive(1503)
    cold = {int(h): row for h, row in source["sites"].items()}
    registers = []
    exposures = []
    serial_changed = []
    tasks = {}
    code = []
    for m in range(16):
        src = source["modes"]["location"]["runs"][str(m)]["words"]
        ctrl = controls[str(m)]
        if ctrl["serial"] != src:
            serial_changed.append(m)
        banks = {
            which: after_source(cold, book(raw))
            for which, raw in (("native", src), ("serial", ctrl["serial"]))
        }
        assert banks["native"] == banks["serial"]
        # Independent source reading from four local opening/debit balances.
        bits = [
            banks["native"][h]["debit"] - banks["native"][h]["credit"] - 3
            for h in (0, 2, 4, 6)
        ]
        assert all(i in (0, 1) for i in bits)
        x, y = sum(bits[2:]), sum(bits[:2])
        c = banks["native"][47]["credit"]
        d = banks["native"][47]["debit"]
        markers = []
        local = []
        intervals = []
        for raw in data[f"1503/{m}"]["flights"]:
            w = bytes.fromhex(raw["47"])
            markers.append([c + d, 1])
            local.append((c, d, w))
            arrived = sum((q & 7) >= 3 for q in w)
            intervals.append(arrived)
            c += arrived
            d += len(w) - arrived
        registers.append(local)
        exposures.append((-1) ** (x + y))
        a, b, e = (intervals[n - 1] for n in (7, 14, 43))
        assert a in (0, 3) and b in (0, 3) and e in (0, 1, 3, 4)
        X = 2 - a // 3 - int(e % 3 == 0)
        Y = 2 - int(b == 0) - int(e >= 3)
        assert (X, Y) == (x, y)
        # Window 14's first outgoing door also resolves the remaining source location.
        bits01 = [int(e >= 3), int(b == 0)]
        bit2 = int((local[13][2][0] & 7) == 2)
        identified = bits01 + [bit2, 2 - X - bit2]
        assert identified == [1 - b for b in bits]
        code.append(dict(credits=[a, b, e], regionalCounts=[X, Y]))
        # Copying the native full directional/clock state is licensed by the
        # identical source counters and the native check on all 43 fresh words.
        state = banks["native"]
        flights = data[f"1503/{m}"]["flights"]
        for raw in flights[:43]:
            state = after_source(state, book(raw))
        bracket = markers[:43] + [[markers[43][0], 9]]
        for mode in ("native/true", "native/reverse", "native/blind", "serial/true"):
            trial = ctrl[mode]
            assert trial["fundingAt47"] == bracket
            early = (X - Y) % 2 == 0
            if mode.endswith("/blind"):
                early = True
            if mode.endswith("/reverse"):
                early = not early
            result = inspect_task(state, trial["task"], early)
            tasks[f"{m}/{mode}"] = result
        assert tasks[f"{m}/native/true"] == tasks[f"{m}/serial/true"]

    # Check all 64 single windows, even with both local clock counters at their
    # start. Then give the best binary response from any single/pair of windows.
    def gain(keys):
        coeff = Counter()
        for key, sign in zip(keys, exposures, strict=True):
            coeff[key] += sign
        return sum(max(0, s) for s in coeff.values())

    single = max(gain([s[i] for s in registers]) for i in range(64))
    paired = max(
        gain([(s[i], s[j]) for s in registers]) for i, j in combinations(range(64), 2)
    )
    assert single == 0 and 0 < paired < 8
    gains = {}
    for mode in ("native/true", "native/reverse", "native/blind", "serial/true"):
        gains[mode] = str(
            Fraction(
                sum(
                    s * tasks[f"{m}/{mode}"]["beforeMarker"]
                    for m, s in enumerate(exposures)
                ),
                16,
            )
        )
    assert list(gains.values()) == ["1/2", "-1/2", "0", "1/2"]
    return dict(
        sourceClockCode=code,
        changedReorderedSourceWords=serial_changed,
        maximumSingleSlope="0",
        maximumPairSlope=str(Fraction(paired, 16)),
        fullDecoderSlope="1/2",
        paymentSlopes=gains,
        receipts=tasks,
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    out = json.dumps(analyze(), sort_keys=True, separators=(",", ":")) + "\n"
    dest = HERE / "clock-readings.json"
    if args.record:
        dest.write_text(out)
    assert out == dest.read_text()
    print(
        "Three 47-clock intervals recover both regional counts; all two-window bounds and 64 paid tasks verified."
    )
