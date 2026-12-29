"""Replay a fixed six-history sector from earlier and held W-to-peer tickets."""

from collections import Counter
from itertools import pairwise, product
from math import isclose, log2
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
PROBE = run_path(str(HERE.parent / "read.py"))
CHANNEL = PROBE["CHANNEL"]
SOURCE = CHANNEL["SOURCE"]
load = CHANNEL["load"]
WORDS = ("00", "01", "10", "11")


def sums(history):
    return tuple(int(i) + int(j) for i, j in zip(*history, strict=True))


# This definition is the same for both ages, both schedules and both collars.
SECTOR = tuple(
    h for h in product(WORDS, repeat=2) if sums(h)[0] == 1 and sums(h)[1] > 0
)
DEGREES = Counter(sums(h) for h in SECTOR)
PAIR = ((1, 1), (1, 2))


def summary(stream):
    counts = Counter(h for h in pairwise(stream) if h in SECTOR)
    dates = Counter()
    for h, count in counts.items():
        dates[sums(h)] += count
    n = dates.total()
    assert n and DEGREES == {PAIR[0]: 4, PAIR[1]: 2}
    k = sum(count * log2(DEGREES[y]) for y, count in dates.items()) / n
    gap = sum(
        (count / n) * log2(6 * count / (n * DEGREES[y])) for y, count in dates.items()
    )
    assert isclose(log2(6) - PROBE["entropy"](dates) - k, gap, abs_tol=1e-12)
    full_dates = all(6 * dates[y] == n * DEGREES[y] for y in PAIR)
    full_histories = all(counts[h] * 6 == n for h in SECTOR)
    assert (not full_histories or full_dates) and full_dates == isclose(
        gap, 0, abs_tol=1e-12
    )
    return (
        tuple(counts[h] for h in SECTOR),
        tuple(dates[y] for y in PAIR),
        full_dates,
        full_histories,
    )


def held_streams(record, prior, original, src, panel, date_archive):
    w, p, z, roster = (record[k] for k in ("w", "peer", "z", "roster"))
    assert (
        w == panel["path"][len(panel["path"]) // 2] and roster[str(w)]["doors"][1] == p
    )
    decoder = CHANNEL["date_decoder"](date_archive["tests"]["00/00"], z)
    streams = {}
    for mode in ("early", "ordinary"):
        start = SOURCE["initial_credits"](src, panel, "00", "both", w, p)
        if mode == "early":
            _, start = SOURCE["settings"](
                [prior["pilot"]["early"]], w, p, roster, start
            )
            history = prior["early"]
        else:
            history = [s[1] for s in original["flights"]["00"]["shots"]] + prior[
                "later"
            ]
        for i, window in enumerate(("first", "next")):
            seq, start = SOURCE["settings"](
                history[24 * i : 24 * (i + 1)], w, p, roster, start
            )
            signed = prior["outputs"][mode + " " + window]
            assert seq == [
                "".join(str(value - 1) for _, value in report) for report in signed
            ]
            streams[mode + " " + window] = seq
        for window in ("49-72", "73-96"):
            shot = record["windows"][mode + " " + window]
            assert (
                tuple(shot["start"]) == start
                and shot["z_open"] == 9
                and len(shot["driver"]) == 24
            )
            for frame in shot["driver"]:
                PROBE["TRACE"](w, frame, roster)
            seq, start = SOURCE["settings"](shot["driver"], w, p, roster, start)
            assert list(start) == shot["end"]
            for history_pair, report in zip(
                pairwise(seq), shot["reports"], strict=True
            ):
                value = CHANNEL["decode"](CHANNEL["receipts"](report), decoder)
                assert value == sums(history_pair)
            streams[mode + " " + window] = seq
    return streams


def main():
    held = load(HERE / "books.json.gz")
    src, _, panels, original = SOURCE["source_books"]()
    old = load(HERE.parents[2] / "books.json.gz")
    date_archive = load(HERE.parents[1] / "dates.json.gz")
    probes = load(HERE.parent / "books.json.gz")
    hits = {}
    native_pairs = accepted = 0
    for width, r in held.items():
        streams = held_streams(
            r,
            old[width],
            original[width],
            src,
            panels[width],
            date_archive[width],
        )
        for name, sequence in streams.items():
            n, dates, sat, all_equal = summary(sequence)
            if name.endswith(("49-72", "73-96")):
                native_pairs += len(sequence) - 1
                accepted += sum(n)
            if sat:
                hits[width, name] = n
            print(
                width,
                name,
                "six histories",
                n,
                "dates",
                dates,
                "full dates/inputs",
                sat,
                all_equal,
            )
        # Independently acquired 16-probe geometry at W for the two accepted date codes.
        # Each code had a pilot and real preparations with exactly matching complete survey books.
        raw = probes[width]
        rate = {}
        for code in PAIR:
            phases = raw["runs"]["00/00"]["dates/pilot" + "".join(map(str, code))][
                "frames"
            ]
            words = [CHANNEL["receipts"](f.get(str(r["w"]), "")) for f in phases]
            rate[code] = (sum(map(len, words)), sum(bool(seq) for seq in words))
            for h in SECTOR:
                if sums(h) == code:
                    assert (
                        raw["runs"]["/".join(h)]["dates/ordinary"]["frames"] == phases
                    )
        assert [rate[y] for y in PAIR] == {
            "3": [(10, 7), (10, 5)],
            "5": [(9, 5), (10, 6)],
        }[width]
    assert hits == {
        ("3", "early first"): (1, 1, 1, 1, 1, 1),
        ("3", "ordinary 73-96"): (2, 1, 1, 1, 0, 1),
    }
    assert (native_pairs, accepted) == (151, 63)
    print(
        "Exactly one of eight held date windows saturates. None of the eight has six equal history counts."
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
