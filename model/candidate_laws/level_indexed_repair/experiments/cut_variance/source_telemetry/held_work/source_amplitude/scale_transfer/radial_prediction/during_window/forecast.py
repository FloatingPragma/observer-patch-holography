"""Forecast a fresh probe's route and endpoint clock readings using earlier observer books."""

from argparse import ArgumentParser
from collections import Counter
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
read = run_path(str(HERE / "read_mid.py"))["read"]
get_source = run_path(
    str(
        read["CUT"].parent
        / "transverse_survey/reciprocal_beams/boundary_range/free_return/source_records.py"
    )
)["source_archive"]
book = read["book"]


def calibrate(cold, words, region):
    # Certify the labelled contacts from the two observers' cold journals.
    # Each passage deposits the same compact payload on both ends.
    sent = {}
    hits = {}
    reference = {}
    for h, w in words.items():
        out = [bytearray() for _ in range(3)]
        for value in w:
            port = value & 7
            if port < 3:
                out[port].append(value >> 3)
            else:
                origin = cold[h]["priority"][port - 3]
                if origin in region:
                    hits.setdefault((origin, h), bytearray()).append(value >> 3)
        last = [v & 7 for v in w if v & 7 < 3]
        if h in region:
            assert len(last) >= 3
            assert all(b == (a + 1) % 3 for a, b in zip(last, last[1:]))
            reference[h] = (last[-1] + 1) % 3
            for port, tape in enumerate(out):
                assert tape
                sent[h, cold[h]["near"][port]] = tape
        assert [len(x) for x in out] == cold[h]["sent"]
        assert len(last) == cold[h]["debit"] and len(w) - len(last) == cold[h]["credit"]
    assert sent == hits
    return reference


def predict(cold, region, calibration, earlier):
    # Dates and ordinals are local observed counts. Wherever a port got an
    # extra issue in the finite cyclic record its next door is determined
    # even when the home has not supplied the last three cold issues.
    counts = {h: list(cold[h]["sent"]) for h in calibration}
    known = {}
    credit = {h: cold[h]["credit"] for h in cold}
    version = {h: cold[h]["credit"] + cold[h]["debit"] for h in cold}
    for w in earlier:
        for h, tape in w.items():
            version[h] += len(tape)
            for x in tape:
                p = x & 7
                if p >= 3:
                    credit[h] += 1
                elif h in region:
                    counts[h][p] += 1
                    known[h] = (p + 1) % 3
    unknown = set()
    for h in calibration:
        if h not in known:
            c = counts[h]
            if len(set(c)) == 1:
                unknown.add(h)
                known[h] = calibration[h]
            elif c.count(max(c)) == 1:
                known[h] = (c.index(max(c)) + 1) % 3
            else:
                known[h] = c.index(min(c))
    home = 0
    needed = set()
    out = []
    while home in region:
        if home in unknown:
            needed.add(home)
        p = known[home]
        target = cold[home]["near"][p]
        known[home] = (p + 1) % 3
        counts[home][p] += 1
        version[home] += 1
        version[target] += 1
        credit[target] += 1
        out.append(
            (
                (home, p, counts[home][p]),
                (home, version[home], credit[home]),
                (target, version[target], credit[target]),
            )
        )
        home = target
    return out, needed


def check():
    calibration_books = read["load"](HERE / "cold-books.json.gz")
    archives = [
        read["load"](HERE / name) for name in ("books.json.gz", "held-books.json.gz")
    ]
    all_trials = {**archives[0], **archives[1]}
    result = {}
    for seed in (1499, 1500, 1501, 1502, 1503):
        source = get_source(seed)
        cold = {int(h): s for h, s in source["sites"].items()}
        (sink,) = {v for s in cold.values() for v in s["near"] if v not in cold}
        region, boundary = list(read["rims"](cold, sink))[8]
        words = book(calibration_books[str(seed)])
        assert words.keys() == region | {v for _, v in boundary}
        calibration = calibrate(cold, words, region)
        summary = Counter()
        histogram = Counter()
        required = set()
        for m in range(16):
            first = book(source["modes"]["location"]["runs"][str(m)]["words"])
            for when in ("during", "after"):
                both = []
                for mode in ("balanced", "opposed"):
                    tapes = all_trials[f"{seed}/{m}/{mode}/{when}"]["tapes"]
                    before = [first, book(tapes["early"])]
                    if when == "after":
                        before.append(book(tapes["late"]))
                    predicted, needed = predict(cold, region, calibration, before)
                    prefix = cold
                    for w in before:
                        prefix = read["after_source"](prefix, w)
                    actual = read["fresh_route"](prefix, book(tapes["probe"]), region)
                    assert predicted == [hop[:3] for hop in actual]
                    both.append(actual)
                    summary["predictedTransfers"] += len(predicted)
                    histogram[len(needed)] += 1
                    required.update(needed)
                a, b = both
                summary[f"{when}DifferentDatedRoutes"] += [hop[:3] for hop in a] != [
                    hop[:3] for hop in b
                ]
                summary[f"{when}DifferentLastTicketOrDates"] += a[-1][:3] != b[-1][:3]
                summary[f"{when}DifferentFullReceipts"] += a != b
        result[str(seed)] = dict(
            **summary,
            coldLastDoorNeededPerForecast=dict(sorted(histogram.items())),
            homesThatUsedAColdLastDoor=sorted(required),
            workingHomes=len(region),
        )
    return result


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(check(), indent=2) + "\n"
    dest = HERE / "forecasts.json"
    if args.record:
        dest.write_text(raw)
    assert raw == dest.read_text()
    print(
        "320 complete transfer forecasts compared with withheld probe tickets and local credit readings."
    )
