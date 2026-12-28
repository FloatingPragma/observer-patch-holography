"""Build the two-intervention reader first, then compare with actual v0.1 receipts."""

import argparse
from collections import Counter
import json
from hashlib import sha256
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from model import LENGTH, PLANS, PUBLIC, build_reader, derive, load

sys.path.insert(0, str(PUBLIC / "experiments/three_source"))
from acquire import cold_bank, read_exposure, readers, settle


def bits(raw):
    return bytes((v & 7) >= 3 for v in raw)


def online(book, dictionary):
    """Read positive local entries until the model-derived stopping word arrives."""
    prefix = bytearray()
    for entry in book:
        prefix.append(entry)
        if len(prefix) >= LENGTH:
            prediction = dictionary.get(bytes(prefix))
            if prediction is not None:
                return len(prefix), prediction
    return None


def reacquire_tie(label, length, derived_word):
    seed, i, j, intervention = label
    start = settle(cold_bank(seed), {0: i, 1: j})
    if intervention:
        start = settle(start, {8: 1})
    pulse = settle(start, {0: 178})
    start_entry = int(start.credit[0] + start.debit[0])
    raw = pulse.words(0)[start_entry:].tobytes()
    observed = bits(raw)
    assert observed == derived_word
    event = next(r for r in pulse.journal(0) if r["version"] == start_entry + length)
    initial_credit = int(start.credit[0])
    assert event["clock"]["credit"] == initial_credit + sum(observed[:length])
    assert event["kind"] == ("credit" if observed[length - 1] else "debit")
    actual = [read_exposure(pulse, settle(pulse, plan), *readers(pulse))[0] for plan in PLANS]
    return dict(
        preparation=label, sourceEntryAtReadStart=start_entry, sourceCreditAtReadStart=initial_credit,
        localEntries=len(raw), compactWords=raw.hex(), firstDistinguishingEntry=length,
        sourceCreditBeforeEntry=initial_credit + sum(observed[:length - 1]),
        signedDistinguishingEvent=event, actualFourUnitReadings=actual,
    )


def score():
    # This stage reads only the topology and the original initial paying sides.
    derived = derive()
    dictionary, ties = build_reader(derived)
    table = json.dumps(derived, separators=(",", ":")).encode()
    by_label = {
        tuple(label): (sides, bytes.fromhex(w), tuple(map(tuple, readings)))
        for label, sides, w, readings in derived
    }
    assert len(by_label) == 3888
    # Only now open measured books, after all predictions and stops are fixed.
    extended = {label: reacquire_tie(label, length, word) for label, (length, word) in ties.items()}
    counts = Counter()
    outcomes = set()
    first_words = set()
    for seed in (1879, 1901):
        for intervention in (0, 1):
            archive = (f"transfer-{seed}" if intervention else f"bulk-178-{seed}") + ".json.gz"
            records = load(HERE.parent / archive)
            for row in records["records"] if intervention else records:
                if intervention:
                    opening, compact, readings = row["opening"], row["compactPrefix"], row["readout"]
                else:
                    opening, compact, readings = row["preparation"], row["local"]["0"], row["held"]
                label = (seed, *opening, intervention)
                sides, expected_word, expected_readings = by_label[label]
                observed = bits(bytes.fromhex(compact))
                if intervention:
                    assert sides == row["initialSides"]
                assert expected_word == observed[:LENGTH]
                assert expected_readings == tuple(map(tuple, readings))
                first_words.add(expected_word)
                outcomes.add(expected_readings)
                if label in extended:
                    extra = extended[label]
                    assert extra["compactWords"].startswith(compact)
                    assert extra["actualFourUnitReadings"] == readings
                    observed = bits(bytes.fromhex(extra["compactWords"]))
                length, blind_readings = online(observed, dictionary)
                assert blind_readings == tuple(map(tuple, readings))
                counts[intervention, length] += 1
    samples = list(extended.values())
    assert len(samples) == 2
    raw_a, raw_b = [bytes.fromhex(w["compactWords"]) for w in samples]
    a, b = bits(raw_a), bits(raw_b)
    length = samples[0]["firstDistinguishingEntry"]
    assert length == samples[1]["firstDistinguishingEntry"]
    assert raw_a[:LENGTH] == raw_b[:LENGTH]
    assert a[:length - 1] == b[:length - 1] and a[length - 1] != b[length - 1]
    assert samples[0]["actualFourUnitReadings"] != samples[1]["actualFourUnitReadings"]
    assert sum(counts.values()) == 3888 and all(l in (LENGTH, length) for _, l in counts)
    result = dict(
        originalCalibratedProfiles=1944, allowedExtraGrantsAt8=[0, 1],
        frozenFirst155ModelSHA256=sha256(table).hexdigest(),
        distinctObservedFirst155=len(first_words), distinctPairsOfOutletVectors=len(outcomes),
        first155ConflictingClasses=1,
        maximumCorrectIfForcedToGuessAt155=len(by_label) - 1,
        minimumSufficientWorstCaseEntries=length,
        matchingCompactBytesBeforeFirstDifference=next(
            i for i, (x, y) in enumerate(zip(raw_a, raw_b)) if x != y),
        measuredCommonReceiptsAtOneShorter=sum(a[:length - 1]),
        observerStops=[
            dict(extraGrantAt8=k, localEntry=l, preparations=n)
            for (k, l), n in sorted(counts.items())
        ],
        independentlyCheckedObserverForecasts=2 * sum(counts.values()),
    )
    return result, samples


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    report, witnesses = score()
    for name, value in (("result.json", report), ("tie-books.json", witnesses)):
        out = json.dumps(value, indent=2) + "\n"
        if args.write:
            (HERE / name).write_text(out)
        else:
            assert (HERE / name).read_text() == out
    print(json.dumps(report, indent=2))
