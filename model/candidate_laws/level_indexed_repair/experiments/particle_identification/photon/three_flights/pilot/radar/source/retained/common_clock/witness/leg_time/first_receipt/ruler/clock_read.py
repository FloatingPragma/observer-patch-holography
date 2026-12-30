"""Check the passage types and report ordinals on the clocks in the recorded books."""

from collections import Counter
from fractions import Fraction
from itertools import groupby, pairwise
import json
import gzip
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
COMMON = next(p for p in HERE.parents if p.name == "common_clock")
G = run_path(str(COMMON / "read.py"))
CREST = (
    next(p for p in COMMON.parents if p.name == "experiments")
    / "collective_current/phase_transport/radiated_phase/crest_clocks/third/on_ticket"
)
F, P, R, B = 62737, 63112, 62742, 62832


def ordinal_blocks(page):
    counts = Counter()
    intake = []
    for side, words in groupby(page, lambda x: x[0]):
        events = []
        for s, v, _ in words:
            counts[s, v] += 1
            events.append((v, counts[s, v]))
        if side == "in":
            intake = events
        else:
            if intake:
                yield intake, events[:3]
            intake = []


def stages(page, previous, following):
    result = {}
    for ins, outs in ordinal_blocks(page):
        before = tuple(v for v, _ in ins)
        after = tuple(v for v, _ in outs)
        for i, (v, k) in enumerate(ins):
            if v != previous:
                continue
            choices = [(j, q) for j, (w, q) in enumerate(outs) if w == following]
            if choices:
                ((j, ordinal),) = choices
                result[k] = (
                    (before, after, i, j),
                    ordinal,
                )
    return result


def signatures(records):
    route = [(F, R, F), (R, F, B), (F, B, F), (B, F, R), (F, P, 63201)]
    return [stages(records[h], a, b) for a, h, b in route]


def check(raw, n, dense, late, arm, references, guide_time, pairs=False):
    log, _ = G["signed"](raw, False)
    decoded = signatures(log)
    for i in range(1, n + 2):
        for k, (pre, post) in enumerate(((0, 0), (0, 0), (0, 1), (1, 1), (0, 0))):
            form, target = decoded[k][i + pre]
            for reference in references:
                prior, ordinal = reference[k][1 + pre]
                assert form == prior and ordinal == 1 + post and target == i + post, (
                    k,
                    i,
                )
    shared = list(ordinal_blocks(log[F]))
    for k in range(1, n + 3):
        assert shared[2 * k - 2] == ([(B, k), (P, k)], [(P, k), (R, k)])
    count = 0
    dates = []
    for side, w, _ in log[1945]:
        if (side, w) == ("out", 1950):
            count += 1
        if (side, w) == ("in", 1932):
            dates.append(count)
    assert len(dates) == (n + 2 if dense else (4 if pairs else 2))
    if dense:
        assert all(b - a == 2 for a, b in pairwise(dates))
    elif pairs:
        assert dates == [dates[0] + j for j in (0, 2, 2 * n, 2 * n + 2 + late)]
    else:
        assert dates[-1] - dates[0] == 2 * n + late
    book = log[1950]
    (left,) = [j for j, (s, v, _) in enumerate(book) if (s, v) == ("out", 1947)]
    (right,) = [j for j, (s, v, _) in enumerate(book) if (s, v) == ("in", 1949)]
    assert (
        sum(s == "in" and v == 1945 for s, v, _ in book[left + 1 : right]) == guide_time
    )
    if dense or pairs:
        previous = P
        for index, (station, next_station) in enumerate(
            zip(arm, (*arm[1:], 1945), strict=True)
        ):
            passage = stages(log[station], previous, next_station)
            # All reports reach the splitter and its first payee. Only the
            # selected ones are passed onward as paid reports.
            early = 2
            last = n + 2 if dense or index <= 1 else 4
            early_out = 2
            last_out = n + 2 if dense or index == 0 else 4
            assert passage[early][1] == early_out and passage[last][1] == last_out
            matched = passage[early][0] == passage[last][0]
            assert matched == (not (pairs and late and station == 1932)), (
                station,
                index,
                late,
            )
            if dense:
                assert all(passage[k] == (passage[2][0], k) for k in range(2, n + 3))
                assert passage[1][0] != passage[2][0]
            previous = station
    return dates


def references():
    rows = G["load"](CREST / "survey.json.gz")
    far = run_path(str(CREST / "common.py"))
    reference = []
    for win in (0, 1):
        row = rows[f"{win}/2/three/plain"]
        ev = far["decode"](row, row["cuts"]["zero"])
        reference.append(
            signatures(
                {
                    u: [("out" if v > 0 else "in", abs(v), bits) for v, bits in w]
                    for u, w in ev.items()
                }
            )
        )
    return reference


def main():
    raw = json.loads(gzip.decompress((HERE / "reports.json.gz").read_bytes()))
    ref = references()
    arm = json.loads((HERE / "line.json").read_text())
    assert len(arm) == 364 and arm[0] == 63201 and arm[-1] == 1932
    assert len(raw) == 9
    for key, row in raw.items():
        n, dense, late, sector, target = map(int, key.split("/"))
        dates = check(
            row,
            n,
            dense,
            late,
            arm,
            ref,
            (19 if sector == 2 else 23) + int(target == 189),
        )
        print(key, len(dates), dates[0], dates[-1], flush=True)
    long = G["load"](HERE / "long.json.gz")
    assert set(long) == {"0", "1"}
    for key, row in long.items():
        dates = check(row, 2048, False, int(key), arm, ref, 23, pairs=True)
        print("2048", key, dates)
    for n in (128, 256, 2048):
        print(
            n,
            "common period ratio strictly between",
            Fraction(2 * n - 1, n),
            Fraction(2 * n + 1, n),
        )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
