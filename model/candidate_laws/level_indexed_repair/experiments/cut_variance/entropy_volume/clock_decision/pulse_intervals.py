"""Read two-clock intervals between consecutive matched 45-to-66 payments."""

import argparse
from collections import Counter
from fractions import Fraction
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
MATERIAL = HERE.parent / "material_probe"
sys.path.insert(0, str(MATERIAL))
from read_probe import BASE, MASKS, after_source, book, load, transfers  # noqa: E402


def clocks(rows):
    # transfer fields: ticket ordinal, sender entry/credit, recipient entry/credit.
    assert all(b[0] == a[0] + 1 for a, b in zip(rows, rows[1:]))
    return [[ordinal, sent, received] for ordinal, _, sent, _, received in rows]


def deltas(rows):
    return [[b[1] - a[1], b[2] - a[2]] for a, b in zip(rows, rows[1:])]


def compare(seed, decisions):
    parent = BASE if seed == 1500 else BASE / "nested_sources"
    original = load(parent / f"books-202-{seed}.json.gz")
    sites = {int(h): s for h, s in original["sites"].items()}
    raw = load(MATERIAL / f"paired-{seed}.json.gz")
    marked = load(MATERIAL / "tagged-paired.json.gz") if seed == 1500 else {}
    out = {}
    other_pairs = Counter()
    for m in MASKS:
        key = str(m)
        before = original["modes"]["location"]["runs"][key]["words"]
        # Opening and archived suffix at the two endpoints determine both local dates.
        st = after_source(sites, book(before))
        rows = transfers(book(raw[key]["11+10"]), st, 45, 66)
        for mode in marked.values():
            repeated = transfers(book(mode[key]["words"]), st, 45, 66)
            assert (
                repeated == rows
            )  # tickets, dates and entries survive both tag policies
        train = clocks(rows)
        gaps = deltas(train)
        assert min(min(pair) for pair in gaps) > 0
        assert gaps[6] == [3, 3]
        assert gaps[7] == [3, 1 if seed == 1500 and m == 11 else 3]
        if seed == 1500:
            assert train[6:9] == [
                [645, 1930, 1961],
                [646, 1933, 1964],
                [647, 1936, 1965 if m == 11 else 1967],
            ]
            # In the two held decision circuits the ninth pulse carries the
            # yes/no answer in opposite label dictionaries. The timing agrees.
            for mode in ("direct", "reversed"):
                arm = decisions[key][mode]
                matching = [(s, r) for s, r in arm["contacts"] if s[4] == [45, 0, 647]]
                ((send, receipt),) = matching
                assert send[3] == 66 and receipt[3] == 45
                assert send[4:] == receipt[4:]
                assert [send[4][2], send[0], send[1], receipt[0], receipt[1]] == rows[8]
                assert (send[5] & 24) == (
                    8 if ((m == 11) == (mode == "direct")) else 16
                )
        else:
            assert train[6:9] == [
                [644, 1929, 1960],
                [645, 1932, 1963],
                [646, 1935, 1966],
            ]
        # Hold out every other adjacent pair with the same sender spacing.
        controls = []
        for rank, (sender, receiver) in enumerate(gaps, 1):
            if sender == 3 and rank != 8:
                controls.append([rank, rank + 1, receiver])
                other_pairs[receiver] += 1
        rate = Fraction(gaps[7][1], gaps[7][0])
        reference = Fraction(gaps[6][1], gaps[6][0])
        out[key] = dict(
            paidTrain=train,
            consecutiveIntervals=gaps,
            receiverGapsAtOtherThreeCreditEmissions=controls,
            eighthToNinthRatio=str(rate),
            ratioToPrevious=str(rate / reference),
        )
    if seed == 1500:
        assert out["11"]["paidTrain"] == [
            [639 + i, 1912 + 3 * i, received]
            for i, received in enumerate(
                (1946, 1947, 1949, 1951, 1954, 1958, 1961, 1964, 1965, 1968)
            )
        ]
        assert out["11"]["consecutiveIntervals"] == [
            [3, n] for n in (1, 2, 2, 3, 4, 3, 3, 1, 3)
        ]
        assert all(row["consecutiveIntervals"][0] == [3, 1] for row in out.values())
    return dict(
        arms=out,
        otherThreeCreditIntervalsByReceiverGap={
            str(k): v for k, v in sorted(other_pairs.items())
        },
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    opt = parser.parse_args()
    if not __debug__:
        parser.error("Verification needs assertions")
    reports = json.loads((HERE / "decisions.json").read_bytes())
    result = {str(s): compare(s, reports) for s in (1500, 1501)}
    path = HERE / "pulse-intervals.json"
    if opt.record:
        path.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    else:
        assert json.loads(path.read_bytes()) == result
    for seed, row in result.items():
        print(
            seed,
            "other 3-credit emitter intervals by receiver gap:",
            row["otherThreeCreditIntervalsByReceiverGap"],
        )
