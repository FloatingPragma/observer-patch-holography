"""Recover one independently verified source bit using only observer 0's new entries."""

import argparse
from fractions import Fraction
import gzip
import json
from math import log
from pathlib import Path

HERE = Path(__file__).resolve().parent
TELEMETRY = HERE.parent
CUT = TELEMETRY.parent
MASKS = (0, 4, 8, 12)


def load(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def fibers(words, length):
    groups = {}
    for m, word in words.items():
        assert len(word) >= length
        groups.setdefault(word[:length], []).append(m)
    return list(groups.values())


def stats(groups, targets, probability):
    """Optimal error and conditional entropy of a binary question for this reading."""
    error = Fraction(0)
    entropy = 0.0
    for group in groups:
        mass = [
            sum((probability[m] for m in group if targets[m] == bit), Fraction(0))
            for bit in (0, 1)
        ]
        error += min(mass)
        entropy -= sum(float(w) * log(float(w / sum(mass))) for w in mass if w)
    return error, entropy


def entropy_slope(groups, targets, probability, derivative):
    """dH(X | R)/dt on fixed fibres at a fully supported reference."""
    slope = 0.0
    for group in groups:
        total = sum(probability[m] for m in group)
        for bit in (0, 1):
            same = [m for m in group if targets[m] == bit]
            if same:
                mass = sum(probability[m] for m in same)
                rate = sum(derivative[m] for m in same)
                slope -= float(rate) * log(float(mass / total))
    return slope


def stops(words, targets):
    probability = {m: Fraction(1, 4) for m in MASKS}
    results = []
    for k in range(1, 161):
        groups = fibers(words, k)
        if not results or groups != results[-1]["groups"]:
            error, entropy = stats(groups, targets, probability)
            results.append(
                dict(
                    firstEntry=k,
                    groups=groups,
                    uniformError=str(error),
                    uniformMissingNats=entropy,
                )
            )
    return results


def main_results():
    archive = load(TELEMETRY / "native.json.gz")
    calibrated = json.loads((TELEMETRY / "receipts.json").read_bytes())
    output = {}
    normalized = {}
    full = {}
    for seed, exp in sorted(archive.items()):
        folder = CUT / "nested_sources" if seed == "1501" else CUT
        old = load(folder / f"books-202-{seed}.json.gz")
        cold = bytes.fromhex(exp["coldBooks"]["4"])
        words, mechanical, targets = {}, {}, {}
        dates, local_stops, mute_checks = {}, {}, {}
        for m in MASKS:
            key = f"{m}/on"
            trial = exp["trials"][key]
            source = old["modes"]["location"]["runs"][str(m)]["words"]
            ledger = cold + bytes.fromhex(source.get("4", ""))
            balance = sum(1 if w & 7 < 3 else -1 for w in ledger) - 3
            assert balance == trial["reports"]["4"]["answer"]
            assert bytes.fromhex(trial["words"]["4"])[0] & 7 >= 3
            assert bytes.fromhex(trial["words"]["4"])[0] >> 3 & 1
            assert balance in (0, 1)
            targets[m] = 1 - balance
            words[m] = bytes.fromhex(trial["words"]["0"])
            mechanical[m] = bytes(w & 7 for w in words[m])
            if seed == "1501":
                quiet = exp["trials"][f"{m}/muteQuestion"]["words"]
                assert quiet.keys() == trial["words"].keys()
                entries = 0
                for home, stream in trial["words"].items():
                    erased = bytes(w & 7 for w in bytes.fromhex(stream))
                    assert bytes.fromhex(quiet[home]) == erased
                    entries += len(erased)
                mute_checks[m] = dict(homes=len(quiet), localEntries=entries)
            before = bytes.fromhex(source.get("0", ""))
            initial = old["sites"]["0"]
            first = initial["debit"] + initial["credit"] + len(before)
            credit = initial["credit"] + sum((w & 7) >= 3 for w in before)
            local_stops[m] = {}
            for k in (130, 160):
                assert len(mechanical[m]) >= k
                local_stops[m][k] = [
                    first + k,
                    credit + sum(w >= 3 for w in mechanical[m][:k]),
                ]
            assert local_stops[m][160] == calibrated[f"{seed}/{key}"]["closedAt"]
            reports = calibrated[f"{seed}/{key}"]["receiverReadings"]
            q = reports["4"]["queryEntry"]
            assert reports["4"]["answer"] == balance
            assert words[m][q - 1] >> 3 & 6 == (2 << balance)
            assert words[m][q - 1] & 7 >= 3
            dates[m] = dict(
                sourceQuestionCredit=trial["reports"]["4"]["firstQuestionCredit"],
                centralAnswerEntry=q,
                centralAnswerCredit=reports["4"]["path"][-1][-1],
            )
        assert targets == {0: 0, 4: 1, 8: 0, 12: 1}
        output[seed] = dict(
            unmarked=stops(mechanical, targets),
            marked=stops(words, targets),
            dates=dates,
            localStopsByMask=local_stops,
        )
        if mute_checks:
            output[seed]["questionMuteMechanicalComparison"] = mute_checks
        normalized[seed], full[seed] = mechanical, words
        assert output[seed]["marked"][-1]["uniformError"] == "0"

    partitions = {seed: fibers(words, 130) for seed, words in normalized.items()}
    assert partitions == {
        "1499": [[0], [4, 12], [8]],
        "1500": [[0, 4], [8, 12]],
        "1501": [[0], [4], [8, 12]],
    }
    groups = partitions["1501"]
    # With arbitrary randomized guesses, a mixed binary fibre gives two
    # opposite-target arms with risks g and 1-g. Guessing fairly on that
    # fibre attains the lower bound 1/2 for the worst individual placement.
    assert [g for g in groups if len({targets[m] for m in g}) > 1] == [[8, 12]]

    # Use the two projections of the same enabled runs. Summing the
    # derivatives of their actual conditional log probabilities checks the
    # factor of two between slope separation and minimum worst residual.
    ref = Fraction(1, 4)
    ref_weights = {0: ref / 2, 4: (1 - ref) / 2, 8: (1 - ref) / 2, 12: ref / 2}
    rates = {m: Fraction(1 if m in (0, 12) else -1, 2) for m in MASKS}
    slopes = {
        "unmarked": entropy_slope(groups, targets, ref_weights, rates),
        "marked": entropy_slope(fibers(full["1501"], 130), targets, ref_weights, rates),
    }
    assert abs(slopes["unmarked"] - log(3) / 2) < 1e-14 and slopes["marked"] == 0
    spread = abs(slopes["unmarked"] - slopes["marked"])
    shared = -(slopes["unmarked"] + slopes["marked"]) / 2
    bound = max(abs(shared + s) for s in slopes.values())
    assert abs(bound - log(3) / 4) < 1e-14 and bound == spread / 2
    exposures = {}
    for t in (
        Fraction(0),
        Fraction(1, 256),
        Fraction(1, 16),
        Fraction(1, 4),
        Fraction(1, 2),
        Fraction(3, 4),
        Fraction(15, 16),
        Fraction(255, 256),
        Fraction(1),
    ):
        probs = dict(zip(MASKS, (t / 2, (1 - t) / 2, (1 - t) / 2, t / 2), strict=True))
        assert probs[4] + probs[12] == probs[8] + probs[12] == Fraction(1, 2)
        error, entropy = stats(groups, targets, probs)
        assert error == min(t, 1 - t) / 2
        for seed, k in (("1499", 0), ("1500", 2), ("1501", 1)):
            e, h = stats(partitions[seed], targets, probs)
            assert e == k * error and abs(h - k * entropy) < 1e-14
        modular = -0.5 * (
            float(t) * log(float(ref)) + float(1 - t) * log(float(1 - ref))
        )
        exposures[str(t)] = dict(
            error=str(error),
            conditionalEntropy=entropy,
            conditionalReferenceScore=modular,
            fractionalEntropyRate=(
                float(t) / 2 * log(float((1 - t) / t)) if 0 < t < 1 else None
            ),
            natsPerError=entropy / float(error) if error else None,
        )
    # A predictor on all three known openings need not be given an opening ID.
    pooled = {}
    for label, sets in (("unmarked", normalized), ("marked", full)):
        pooled_words = {
            (seed, m): book for seed, books in sets.items() for m, book in books.items()
        }
        truth = {key: targets[key[1]] for key in pooled_words}
        prob = dict.fromkeys(pooled_words, Fraction(1, len(pooled_words)))
        pooled[label] = {}
        for k in (1, 32, 64, 96, 130, 160):
            error, ent = stats(fibers(pooled_words, k), truth, prob)
            pooled[label][k] = dict(uniformError=str(error), conditionalEntropy=ent)
    return dict(
        openings=output,
        calibrated130=exposures,
        equalOpeningMixture=pooled,
        sameOpeningStationarity=dict(
            opening=1501,
            queryEntry=130,
            parameter="t",
            reference=str(ref),
            entropySlopes=slopes,
            separation=spread,
            minimizingSharedTerm=shared,
            minimumWorstAbsoluteResidual=bound,
        ),
        worstPlacementError1501At130="1/2",
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Verification needs assertions")
    result = main_results()
    encoded = json.dumps(result, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(encoded)
    else:
        assert json.loads(path.read_bytes()) == json.loads(encoded)
    for seed, row in result["openings"].items():
        print(
            seed,
            {
                k: [(e["firstEntry"], e["uniformError"]) for e in row[k]]
                for k in ("marked", "unmarked")
            },
        )
