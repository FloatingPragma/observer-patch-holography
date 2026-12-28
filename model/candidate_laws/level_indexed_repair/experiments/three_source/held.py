"""Predict two reserved four-unit exposures from the emitter's relative clock readings."""

import argparse
import gzip
import json
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from acquire import cold_bank, readers, settle, read_exposure, reserve, advance_reserved
from check import load, calibrate

PLANS = ((0, 0, 1, 8), (0, 1, 1, 8))
MASK = {0: 1, 1: 2, 8: 4}


def training():
    dictionary = {}
    single = {}
    for seed in (1879, 1901):
        entries = load(seed)["entries"]
        rules = calibrate(entries)
        assert not rules.keys() & single.keys()
        single.update(rules)
        starts = {(i, j): key for i, j, key, *_ in entries}
        path = HERE / f"probes-{seed}.json.gz"
        for i, j, trace in json.loads(gzip.decompress(path.read_bytes()))["traces"]:
            word = tuple(t for _, t in trace[:16])
            assert word not in dictionary
            dictionary[word] = starts[(i, j)]
    assert len(dictionary) == len(single) == 1944
    return dictionary, single


def predict(word, plan, dictionary, single, updated=True):
    pos = dictionary[tuple(word)]
    if updated:
        for _ in word:
            _, pos = single[pos][1]
    counts = [0] * 6
    for u in plan:
        dest, pos = single[pos][MASK[u]]
        counts[dest] += 1
    return counts


def acquire(seed):
    dictionary, single = training()
    parent = cold_bank(seed)
    outlets, sides = readers(parent)
    correct, stale = [0, 0], [0, 0]
    different = 0
    witness = None
    hist = [{}, {}]
    for j in range(6):
        for i in range(162):
            prep = settle(parent, {0: i, 1: j})
            bank = reserve(prep, {0: 16})
            word = []
            for _ in range(16):
                prior = int(bank.credit[0])
                advance_reserved(bank, [0])
                word.append(int(bank.credit[0]) - prior)
            forecasts = [predict(word, x, dictionary, single) for x in PLANS]
            # Commit both readings as forecasts before either joint run is read.
            same = []
            readings = []
            for k, plan in enumerate(PLANS):
                run = settle(bank, plan)
                expected = forecasts[k]
                counts, _ = read_exposure(bank, run, outlets, sides)
                assert sum(counts) == 4 and counts == expected
                correct[k] += 1
                saved = predict(word, plan, dictionary, single, updated=False)
                stale[k] += int(saved == counts)
                same.append(saved == counts)
                bins = "".join(map(str, counts))
                hist[k][bins] = hist[k].get(bins, 0) + 1
                readings.append(dict(counts=counts, stale=saved))
            different += forecasts[0] != forecasts[1]
            if witness is None and not any(same) and forecasts[0] != forecasts[1]:
                for rec, plan in zip(readings, PLANS):
                    run = settle(bank, plan)
                    rec["books"] = read_exposure(bank, run, outlets, sides, True)[1]
                witness = dict(
                    phase=[i, j],
                    clockIncrements=word,
                    afterProbeCredit=int(bank.credit[0]),
                    outcomes=readings,
                )
    assert witness and correct == [972, 972]
    return dict(
        seed=seed,
        plans=PLANS,
        correct=correct,
        preProbeCorrect=stale,
        dosesDistinguished=different,
        outcomeHistograms=hist,
        witness=witness,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--record", action="store_true")
    p.add_argument("--seed", required=True, type=int, choices=(1879, 1901))
    args = p.parse_args()
    result = acquire(args.seed)
    s = json.dumps(result, indent=2) + "\n"
    path = HERE / f"held-{args.seed}.json"
    if args.record:
        path.write_text(s)
    else:
        assert path.read_text() == s
    print(result["correct"], result["preProbeCorrect"], result["dosesDistinguished"])
