"""Forecast from an unsegmented stream of yes/no door readings at observer 0."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "three_source"))
from acquire import (
    advance_reserved,
    cold_bank,
    encode,
    reserve,
    settle,
    read_exposure,
    readers,
)
from check import load, calibrate
from held import PLANS, MASK


def bit_stream(raw):
    return bytes((w & 7) in (0, 1) for w in raw)


def opening_rows(seed):
    return {(i, j): key for i, j, key, *_ in load(seed)["entries"]}


def observe(bank):
    child = reserve(bank, [0] * 16)
    entry = int(child.debit[0] + child.credit[0])
    for _ in range(16):
        begin = int(child.debit[0] + child.credit[0])
        advance_reserved(child, [0])
        # Verify the preparation. The reader receives no pulse boundaries.
        step = list(child.words(0)[begin:] & 7)
        assert step and step[0] < 3 and len(step) % 2 == 1
        assert all(s >= 3 for s in step[1::2]) and all(s < 3 for s in step[2::2])
    return child, child.words(0)[entry:].tobytes()


def acquire(seed):
    cold = cold_bank(seed)
    records = []
    for i, j in opening_rows(seed):
        _, raw = observe(settle(cold, {0: i, 1: j}))
        records.append([i, j, raw.hex()])
    return records


def prefix_dictionary(records, project):
    labels = {}
    for key, raw in records.items():
        word = project(raw)
        for length in range(1, len(word) + 1):
            prefix = word[:length]
            if prefix not in labels:
                labels[prefix] = key
            elif labels[prefix] != key:
                labels[prefix] = None
    return labels


def recognize(stream, labels):
    prefix = bytearray()
    for bit in stream:
        prefix.append(bit)
        key = labels.get(bytes(prefix))
        if key is not None:
            return key, len(prefix)
    return None, None


def calibration():
    records, rules = {}, {}
    for seed in (1879, 1901):
        keys = opening_rows(seed)
        rules.update(calibrate(load(seed)["entries"]))
        path = HERE / f"local-{seed}.json.gz"
        for i, j, raw in json.loads(gzip.decompress(path.read_bytes())):
            records[keys[i, j]] = bytes.fromhex(raw)
    assert len(records) == len(rules) == 1944
    return records, rules


def forecast(key, rules):
    for _ in range(16):
        _, key = rules[key][1]
    results = []
    for plan in PLANS:
        pos = key
        counts = [0] * 6
        for site in plan:
            dest, pos = rules[pos][MASK[site]]
            counts[dest] += 1
        results.append(counts)
    return results


def verify(seed, labels, rules):
    cold = cold_bank(seed)
    totals = [0, 0]
    last = None
    max_entries = max_ticks = 0
    for (i, j), true_key in opening_rows(seed).items():
        end, raw = observe(settle(cold, {0: i, 1: j}))
        key, n = recognize(((w & 7) in (0, 1) for w in raw), labels)
        assert key == true_key
        forecasts = forecast(key, rules)
        ticks = sum((w & 7) >= 3 for w in raw[:n])
        if n > max_entries:
            last = dict(
                phase=[i, j],
                bits="".join(map(str, bit_stream(raw[:n]))),
                creditIncrease=ticks,
                counts=forecasts,
            )
        max_entries = max(n, max_entries)
        max_ticks = max(ticks, max_ticks)
        for k, plan in enumerate(PLANS):
            run = settle(end, plan)
            actual, _ = read_exposure(end, run, *readers(run))
            assert actual == forecasts[k]
            totals[k] += 1
    return dict(
        seed=seed,
        correct=totals,
        maxEntries=max_entries,
        maxCreditIncrease=max_ticks,
        longestExample=last,
    )


def controls(records, rules):
    kinds = dict(
        doors=lambda r: bytes(w & 7 for w in r),
        anyDebit=lambda r: bytes((w & 7) < 3 for w in r),
        receivedDoorOnly=lambda r: bytes(w & 7 for w in r if (w & 7) >= 3),
        bit=bit_stream,
    )
    result = {}
    for name, project in kinds.items():
        labels = prefix_dictionary(records, project)
        failed, lengths = [], []
        for k, r in records.items():
            key, n = recognize(project(r), labels)
            if key is None:
                failed.append(k)
            else:
                assert key == k
                lengths.append(n)
        row = dict(
            uniqueOnArrival=len(lengths),
            unresolved=len(failed),
            maximumEntriesIfResolved=max(lengths),
        )
        if name == "anyDebit":
            (k,) = failed
            w = project(records[k])
            (other,) = (
                u for u, r in records.items() if u != k and project(r).startswith(w)
            )
            a, b = forecast(k, rules), forecast(other, rules)
            assert a != b and len(w) < len(project(records[other]))
            row["prefixControl"] = dict(
                shorter=k,
                longer=other,
                entries=len(w),
                longerEntries=len(project(records[other])),
                outcomes=[a, b],
            )
        result[name] = row
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    parser.add_argument("--acquire", type=int, choices=(1879, 1901))
    args = parser.parse_args()
    if args.acquire:
        records = acquire(args.acquire)
        path = HERE / f"local-{args.acquire}.json.gz"
        if args.record:
            path.write_bytes(gzip.compress(encode(records), mtime=0))
        assert records == json.loads(gzip.decompress(path.read_bytes()))
        print(args.acquire, len(records))
    else:
        records, rules = calibration()
        labels = prefix_dictionary(records, bit_stream)
        result = dict(
            controls=controls(records, rules),
            held=[verify(seed, labels, rules) for seed in (1879, 1901)],
        )
        path = HERE / "local-readings.json"
        out = json.dumps(result, indent=2) + "\n"
        if args.record:
            path.write_text(out)
        assert path.read_text() == out
        print(
            result["controls"]["bit"],
            [(r["correct"], r["maxCreditIncrease"]) for r in result["held"]],
        )
