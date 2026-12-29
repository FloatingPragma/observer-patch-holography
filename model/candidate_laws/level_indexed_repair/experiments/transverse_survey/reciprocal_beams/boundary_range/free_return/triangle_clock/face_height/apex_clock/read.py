"""Read when a caller can distinguish an enrolled paid reply from its muted request."""

from argparse import ArgumentParser
from collections import Counter
import json
from pathlib import Path
from runpy import run_path

HERE = Path(__file__).resolve().parent
TRI = HERE.parents[1]
FREE = TRI.parent
lab = run_path(str(TRI / "ranging/read.py"))
source = run_path(str(FREE / "source_records.py"))
REF = {9: 18, 11: 22}
END = 16


def after_flights(seed, mask, flights):
    state = source["site_books"](seed, mask)
    bits = [state[h]["debit"] - state[h]["credit"] - 3 for h in (0, 2, 4, 6)]
    assert bits == [1 - ((mask >> j) & 1) for j in range(4)]
    for shot in flights:
        state = source["after_source"](state, source["book"](shot))
    assert len(flights) == 64
    return state, sum(bits) % 2


def read_arm(sites, modes, caller):
    target = 11 if caller == 9 else 9
    bins = {}
    marks = {}
    assert set(sites[9]["near"]) & set(sites[11]["near"]) == {2}
    assert lab["distances"](sites, caller, tuple(REF.values()))[target] == 2
    for mode, arm in modes.items():
        words = lab["book"](arm["words"])
        lab["incidence"](sites, words)
        for h in REF:
            bins[mode, h], marks[mode, h] = lab["observer"](
                sites, words, h, REF[h], budget=END
            )
        cuts = arm["grantsAtVersion"]
        if mode == "quiet":
            assert not cuts
        else:
            assert (
                marks[mode, caller][0][0]
                <= cuts[str(caller)]
                < marks[mode, caller][1][0]
            )
    seen = lab["diff"](bins["pass", target], bins["quiet", target])
    assert set(modes["pass"]["grantsAtVersion"]) == {str(caller)}
    out = {}
    for mode, delay in (("immediate", 0), ("wait", 2)):
        accepted = seen is not None and seen + delay <= END
        cuts = modes[mode]["grantsAtVersion"]
        assert (str(target) in cuts) == accepted
        issued = None
        if accepted:
            issued = seen + delay
            assert bins[mode, target][:issued] == bins["pass", target][:issued]
            ledger = marks[mode, target]
            assert ledger[issued - 1][0] <= cuts[str(target)]
            if issued < END:
                assert cuts[str(target)] < ledger[issued][0]
        heard = lab["diff"](bins[mode, caller], bins["pass", caller])
        if heard is not None:
            assert accepted and heard > issued
        credit = marks[mode, caller]
        out[mode] = dict(
            callerIntervals=None if heard is None else heard - 1,
            callerCredits=None
            if heard is None
            else credit[heard - 1][1] - credit[0][1],
            heardAt=None if heard is None else credit[heard - 1],
            grantAtTarget=issued,
            targetVersion=cuts.get(str(target)),
            changedInterval=None
            if heard is None
            else [bins["pass", caller][heard - 1], bins[mode, caller][heard - 1]],
        )
    return dict(detectedAtTarget=seen, answers=out)


def comparison(a, b):
    if None in a + b:
        return "censored"
    # Vectors contain odd and even observations in the two directions. Give
    # both the common strict-direction sign and the weaker partially tied cases.
    d = [y - x for x, y in zip(a, b, strict=True)]
    if d == [0, 0]:
        return "same"
    if max(d) < 0:
        return "shorterBoth"
    if min(d) > 0:
        return "longerBoth"
    if max(d) == 0:
        return "shorterOneTiedOther"
    if min(d) == 0:
        return "longerOneTiedOther"
    return "oppositeDirections"


def summary(rows, parities, seed):
    pairs = []
    distributions = {}
    words = {}
    for mode in ("immediate", "wait"):
        for h in REF:
            pop = [Counter(), Counter()]
            for m in range(16):
                v = rows[f"{m}/{h}"]["answers"][mode]["callerIntervals"]
                pop[parities[m]]["censored" if v is None else str(v)] += 1
            distributions[f"{h}/{mode}"] = pop
    for m in range(16):
        words[m] = {
            mode: [rows[f"{m}/{h}"]["answers"][mode]["callerIntervals"] for h in REF]
            for mode in ("immediate", "wait")
        }
    for m in range(0, 16, 2):
        e, o = sorted((m, m + 1), key=parities.__getitem__)
        labels = {k: comparison(words[e][k], words[o][k]) for k in words[e]}
        pairs.append(
            dict(
                even=e,
                odd=o,
                evenIntervals=words[e],
                oddIntervals=words[o],
                ordering=labels,
            )
        )
    groups = {}
    for label in ("all", "sevenPriorTies") if seed == 1503 else ("all",):
        arms = (
            pairs
            if label == "all"
            else [p for p in pairs if p["even"] != 10 or p["odd"] != 11]
        )
        groups[label] = {
            mode: dict(Counter(p["ordering"][mode] for p in arms))
            for mode in ("immediate", "wait")
        }
    signed = [Counter(), Counter()]
    for m in range(16):
        word = tuple(words[m]["immediate"] + words[m]["wait"])
        signed[parities[m]][word] += 1
    equal = signed[0] == signed[1]
    matches = sum((signed[0] & signed[1]).values())
    return dict(
        pairs=pairs,
        ordering=groups,
        elapsedDistributions=distributions,
        equalFourReadingDistributions=equal,
        commonWeightOfEight=matches,
    )


def run(seed):
    raw = lab["load"](HERE / f"books-{seed}.json.gz")
    flights = lab["load"](
        FREE / ("held-books.json.gz" if seed == 1503 else "books.json.gz")
    )
    rows = {}
    parities = {}
    for m in range(16):
        state, parities[m] = after_flights(seed, m, flights[f"{seed}/{m}"]["flights"])
        for h in REF:
            rows[f"{m}/{h}"] = read_arm(state, raw[f"{m}/{h}"], h)
    return dict(seed=seed, summary=summary(rows, parities, seed), records=rows)


if __name__ == "__main__":
    p = ArgumentParser(description=__doc__)
    p.add_argument("--held", action="store_true")
    p.add_argument("--record", action="store_true")
    opts = p.parse_args()
    if not __debug__:
        p.error("Assertions required")
    seed = 1503 if opts.held else 1502
    result = run(seed)
    raw = json.dumps(result, indent=2) + "\n"
    path = HERE / f"readings-{seed}.json"
    if opts.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print(seed, result["summary"]["ordering"])
