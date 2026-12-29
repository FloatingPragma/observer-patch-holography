"""Read the science verdict at both ends from the two observers' own journals."""

from argparse import ArgumentParser
from collections import Counter, defaultdict
import gzip
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
flight_reader = run_path(str(HERE / "flights.py"))
SURVEY = HERE.parents[5] / "boundary_survey"
ROUTES = {
    "short": (153, 118, 87, 60, 39, 22, 41, 64, 93),
    "long": (153, 118, 87, 58, 37, 20, 39, 22, 41, 64, 93),
}


def verify_traffic(words, sites):
    """Match FIFO payloads on each directed door, including incidental neighbours."""
    issues, receipts = defaultdict(list), defaultdict(list)
    for key, tape in words.items():
        h = int(key)
        for byte in bytes.fromhex(tape):
            door = byte & 7
            if door < 3:
                issues[h, sites[h]["near"][door]].append(byte >> 3)
            else:
                assert door < 6
                receipts[sites[h]["priority"][door - 3], h].append(byte >> 3)
    assert issues == receipts
    return issues


def advance(mark, h, words):
    tape = bytes.fromhex(words.get(str(h), ""))
    return [mark[0] + len(tape), mark[1] + sum((b & 7) >= 3 for b in tape)]


def read_frames(sites, record, route, start):
    ends = (route[0], route[-1])
    expected = start
    counts, totals = [], Counter()
    for i, words in enumerate(record["words"]):
        marks = record["marks"][i]
        assert all(marks[str(h)] == expected[h] + [[10, 2][i]] for h in ends)
        labelled = verify_traffic(words, sites)
        traffic = Counter({edge: len(values) for edge, values in labelled.items()})
        paid = [traffic[u, v] for u, v in zip(route, route[1:])]
        assert len(set(paid)) == 1 and paid[0] in (1, 2)
        for h in route[:-1]:
            assert [traffic[h, v] for v in sites[h]["near"]] == [paid[0]] * 3
        final_door = 3 + sites[route[-1]]["priority"].index(route[-2])
        own = bytes.fromhex(words[str(route[-1])])
        assert all(b & 7 == final_door for b in own) and len(own) == paid[0]
        counts.append(len(own))
        for (h, v), payloads in labelled.items():
            totals.update((h, v, payload) for payload in payloads)
        expected = {h: advance(marks[str(h)], h, words) for h in ends}
    assert len(counts) == 2 and sum(counts) == 3
    assert all(record["marks"][2][str(h)] == expected[h] + [1] for h in ends)
    return counts[0], expected, totals


def run():
    with gzip.open(HERE / "relay-books.json.gz", "rt") as f:
        records = json.load(f)
    with gzip.open(SURVEY / "books.json.gz", "rt") as f:
        science = json.load(f)
    preparations = flight_reader["enroll"]()
    verdicts = {"report": {}, "constant": {}}
    example = {}
    for key, sites, cuts, *_ in flight_reader["SURVEY"]["cases"]():
        if not key.endswith("/annulus") or key not in science:
            continue
        m = int(key.split("/")[1])
        row, original = records[str(m)], science[key]
        local, end = {}, {}
        for h in (93, 153):
            marks = row["scienceMarks"][str(h)]
            previous = [
                original["startVersions"][str(h)],
                original["startCredits"][str(h)],
            ]
            doors = {
                3 + sites[h]["priority"].index(v)
                for v in sites[h]["near"]
                if v in cuts[8][0]
            }
            n = 0
            for mark, words in zip(
                marks[:2], original["calls"]["229/open"], strict=True
            ):
                assert mark == previous + [1]
                tape = bytes.fromhex(words.get(str(h), ""))
                assert all((b & 7) in doors for b in tape)
                n += len(tape)
                previous = advance(mark, h, words)
            assert marks[2] == previous + [2] and n in (0, 1)
            local[h], end[h] = n, previous
        endpoint_books = {}
        for mounting, route in ROUTES.items():
            traffic = {}
            for mode in verdicts:
                fwd, back = (
                    row[mounting][mode][phase] for phase in ("forward", "backward")
                )
                hears, middle, outgoing = read_frames(sites, fwd, route, end)
                assert hears == 1 + (local[153] if mode == "report" else 0)
                at93 = int(bool(local[93] or hears == 2))
                at153, closing, incoming = read_frames(sites, back, route[::-1], middle)
                assert at153 == 1 + at93
                assert verdicts[mode].setdefault(m, at93) == at93
                traffic[mode] = (outgoing, incoming)
                # Compare every marked word at the two ends. An observer on the
                # displaced segment can check which route was actually used.
                book = [
                    (leg["marks"], [(w["93"], w["153"]) for w in leg["words"]])
                    for leg in (fwd, back)
                ]
                assert endpoint_books.setdefault(mode, book) == book
                issues60 = sum(
                    n
                    for counter in (outgoing, incoming)
                    for (home, _, _), n in counter.items()
                    if home == 60
                )
                assert issues60 == (18 if mounting == "short" else 0)
                # The third observer reports whether its own marked book contains
                # issues during the round trip. Test its frame after the blind cut.
                trial = row[mounting][mode]
                start60, stop60 = trial["witnessMarks60"]
                expected60 = start60
                for leg in (fwd, back):
                    for words in leg["words"]:
                        expected60 = advance(expected60, 60, words)
                assert expected60 == stop60
                route_bit, _, witness_work = read_frames(
                    sites,
                    trial["witness"],
                    (60, 87, 118, 153),
                    {60: stop60, 153: closing[153]},
                )
                assert route_bit == 1 + int(issues60 > 0)
                if mode == "report":
                    honest_witness_work = witness_work
                else:
                    assert honest_witness_work == witness_work
                if m == 10:
                    interval = [end[153][1], back["marks"][1]["153"][1]]
                    assert example.setdefault(mode, interval) == interval
            assert traffic["report"] == traffic["constant"]
    assert len(records) == len(verdicts["report"]) == 16
    affirmative = {
        mode: [sum(w[m] * b for m, b in values.items()) for w in preparations]
        for mode, values in verdicts.items()
    }
    assert example == {"report": [1822, 1827], "constant": [1822, 1826]}
    assert affirmative == {"report": [0, 18], "constant": [0, 8]}
    return dict(
        admittedEach=18,
        positiveVerdictsAtBothEnds=affirmative,
        creditIntervalAt153OnPlacement10=example,
        contactsOneWay={name: len(route) - 1 for name, route in ROUTES.items()},
        routePairsWithIdenticalEndpointWords=2 * len(records),
        pairedIssuesAt60=[18, 0],
        routePairsIdentifiedBy153AfterWitness=2 * len(records),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Enable assertions.")
    payload = json.dumps(run(), indent=2, sort_keys=True) + "\n"
    out = HERE / "reports.json"
    if args.record:
        out.write_text(payload)
    assert out.read_text() == payload
    print(
        "Both observers agree on every admitted release. A constant report erases ten verdicts."
    )
