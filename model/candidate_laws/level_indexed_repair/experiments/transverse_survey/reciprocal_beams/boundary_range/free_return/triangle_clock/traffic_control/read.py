"""Withhold 51's clock and forecast it from two clocks and endpoint door phases."""

from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction as Q
import json
from pathlib import Path
from struct import iter_unpack
import sys

HERE = Path(__file__).resolve().parent
CLOCK = HERE.parent
sys.path.insert(0, str(CLOCK))
from count_rate import SCALE, load, site_books  # noqa: E402

TARGET = 51
METERS = (13, 47)
OP = bytes(i & 7 for i in range(256))
ISSUES = b"\x00\x01\x02"
RECEIPTS = b"\x03\x04\x05"


class Calibration:
    """Integer ring equation with zero source score at each allowed donor."""

    def __init__(self, sites):
        homes = sorted(sites)
        self.homes = homes
        self.near = {h: tuple(sites[h]["near"]) for h in homes}
        assert all(h in self.near[v] for h in homes for v in self.near[h] if v in sites)
        source = load(CLOCK / "potentials.json.gz")["202"]
        x, y, z = [
            dict(zip(homes, source[str(h)], strict=True)) for h in (*METERS, TARGET)
        ]
        a, b = METERS
        k = x[a] * y[b] - x[b] * y[a]
        at13 = z[a] * y[b] - z[b] * y[a]
        at47 = x[a] * z[b] - x[b] * z[a]
        assert k > 0
        self.coefficients = (k, at13, at47)
        score = {a: -at13, b: -at47, TARGET: k}
        w = {h: k * z[h] - at13 * x[h] - at47 * y[h] for h in homes}
        assert w[a] == w[b] == 0 and w[TARGET] > 0
        self.third = Q(w[TARGET], SCALE * k)
        phase = {}
        max_residual = 0
        for h in homes:
            xi = [score.get(v, 0) * SCALE + w.get(v, 0) - w[h] for v in self.near[h]]
            residual = sum(xi)
            max_residual = max(max_residual, abs(residual))
            differences = [3 * entry - residual for entry in xi]
            assert sum(differences) == 0
            phase[h] = (0, differences[0], differences[0] + differences[1])
        self.phase = phase
        self.max_residual = max_residual

    def forecast(self, channels, phase_change, budget):
        k, at13, at47 = self.coefficients
        base = Q(at13 * channels[13] + at47 * channels[47], k)
        # No input from 51's receipt clock, and no donor ID or admitted count.
        estimate = base + Q(phase_change, 3 * k * SCALE)
        error = Q(self.max_residual * budget, 3 * k * SCALE)
        assert error < min(1, self.third) / 2
        return base, estimate, error


def new_hands(sites, calibration):
    assert {h: tuple(s["near"]) for h, s in sites.items()} == calibration.near
    return {h: s["hand"] for h, s in sites.items()}


def relative_turn(start, end_counts_mod_two):
    # Each of 51's three peers discloses only the parity of its receipts from
    # 51. A complete 3-turn toggles all three bits and has no phase effect.
    choices = [
        n
        for n in range(3)
        if any(
            tuple((q + int((j - start) % 3 < n)) % 2 for j in range(3))
            == end_counts_mod_two
            for q in (0, 1)
        )
    ]
    assert len(choices) == 1
    return choices[0]


def independent_words(calibration, sites, hands, words):
    """The forecast is made before the caller reads 51's deposited word."""
    at = {13: 0, 47: 0}
    neighbors = calibration.near[TARGET]
    assert set(neighbors) <= sites.keys()
    phase_change = 0
    budget = 0
    bits = [0, 0, 0]
    for key, encoded in words.items():
        h = int(key)
        if h == TARGET:
            continue
        ops = bytes.fromhex(encoded).translate(OP)
        outgoing = ops.translate(None, RECEIPTS)
        assert not ops.translate(None, ISSUES + RECEIPTS)
        start = hands[h]
        end = (start + len(outgoing)) % 3
        assert (
            outgoing
            == (ISSUES * (len(outgoing) // 3 + 2))[start : start + len(outgoing)]
        )
        hands[h] = end
        phase_change += calibration.phase[h][end] - calibration.phase[h][start]
        # Every issue by 51 is a receipt at one of its three working peers.
        budget += len(ops)
        if h in at:
            at[h] = len(ops) - len(outgoing)
        if h in neighbors:
            slot = 3 + sites[h]["priority"].index(TARGET)
            bits[neighbors.index(h)] = ops.count(slot) % 2
    start = hands[TARGET]
    end = (start + relative_turn(start, tuple(bits))) % 3
    hands[TARGET] = end
    phase_change += calibration.phase[TARGET][end] - calibration.phase[TARGET][start]
    return at, phase_change, budget


def evaluate(calibration, observed, at, phase_change, budget, third):
    base, estimate, bound = calibration.forecast(at, phase_change, budget)
    residual = observed - estimate
    assert abs(residual - third * calibration.third) <= bound
    inferred = round(residual / calibration.third)
    assert inferred == third
    if third == 0:
        assert observed == round(estimate)
    return dict(
        clocks=[at[13], at[47], observed],
        trafficPrediction=float(estimate),
        rawPrediction=float(base),
        rawMatched=round(base) == observed,
        largestPossibleNumericalError=float(bound),
        errorAfterPhases=float(residual),
        inferredThirdGrants=inferred,
    )


def word_scan(calibration, sites, hands, words):
    at, phase, budget = independent_words(calibration, sites, hands, words)
    # 51 reveals its own readings only for scoring the forecast made above.
    hidden = bytes.fromhex(words.get(str(TARGET), "")).translate(OP)
    observed = len(hidden.translate(None, ISSUES))
    return at, phase, budget, observed


def raw_windows(calibration):
    free = CLOCK.parent
    rows = load(free / "books.json.gz") | load(free / "held-books.json.gz")
    assert len(rows) == 80
    groups = {}
    examples = {}
    for key, row in rows.items():
        seed, mask = map(int, key.split("/"))
        sites = site_books(seed, mask)
        hands = new_hands(sites, calibration)
        summary = groups.setdefault(seed, Counter())
        assert len(row["flights"]) == 64
        for n, words in enumerate(row["flights"], 1):
            at, phase, budget, observed = word_scan(calibration, sites, hands, words)
            got = evaluate(calibration, observed, at, phase, budget, 0)
            summary["correct"] += 1
            summary["noPhasesCorrect"] += got["rawMatched"]
            summary["largestError"] = max(
                summary["largestError"], abs(got["errorAfterPhases"])
            )
            if not got["rawMatched"] and mask == 0:
                old = examples.get(seed)
                if old is None or abs(old["rawPrediction"] - old["clocks"][2]) < abs(
                    got["rawPrediction"] - observed
                ):
                    examples[seed] = dict(grant=n, **got)
    return groups, examples


def switch_windows(calibration, source):
    sites = {int(h): s for h, s in source["sites"].items()}
    output = {}
    for order, blocks in source["books"].items():
        hands = new_hands(sites, calibration)
        rows = []
        totals = Counter()
        for words in blocks:
            at, phase, budget, observed = word_scan(calibration, sites, hands, words)
            rows.append(evaluate(calibration, observed, at, phase, budget, 0))
            totals.update(at)
            totals.update({51: observed, "phase": phase, "budget": budget})
        mixed = evaluate(
            calibration, totals[51], totals, totals["phase"], totals["budget"], 0
        )
        output[order] = dict(blocks=rows, sameBankMixture=mixed)
    return output


def source_panel(calibration):
    resistance = CLOCK / "resistance"
    base = load(resistance / "measured-books.json.gz")
    panel = load(resistance / "panel-books.json.gz")
    groups = {}
    for key, arms in panel.items():
        opening, mask = map(int, key.split("/"))
        sites = site_books(opening, mask)
        hands = new_hands(sites, calibration)
        for donor in (13, 47, 51):
            for n in (8, 64, 512):
                block = arms[str(donor)][str(n)]
                ref = base[f"{opening}/0"][str(donor)][str(n)]
                base_words = iter_unpack("<H", bytes.fromhex(ref["issuesU16LE"]))
                changes = iter_unpack("<h", bytes.fromhex(block["deltaIssuesI16LE"]))
                phase = budget = 0
                for h, (original,), (delta,) in zip(
                    calibration.homes, base_words, changes, strict=True
                ):
                    if h == TARGET:
                        continue
                    turns = original + delta
                    assert turns >= 0
                    first = hands[h]
                    last = (first + turns) % 3
                    phase += calibration.phase[h][last] - calibration.phase[h][first]
                    budget += turns
                # These three native per-door counts were bilaterally checked
                # before compression. Only the low bits are used for the phase.
                home_ports = block["clockPorts"]["51"]
                bits = tuple(v % 2 for v in home_ports[:3])
                first = hands[TARGET]
                last = (first + relative_turn(first, bits)) % 3
                phase += (
                    calibration.phase[TARGET][last] - calibration.phase[TARGET][first]
                )
                # At most one issue at 51 per issue elsewhere, plus admissions.
                # The operator supplies a ceiling covering all three doses.
                budget = 2 * budget + 512
                at = {h: sum(block["clockPorts"][str(h)][3:]) for h in METERS}
                got = evaluate(
                    calibration,
                    sum(home_ports[3:]),
                    at,
                    phase,
                    budget,
                    n if donor == 51 else 0,
                )
                key2 = f"{opening}/{donor}/{n}"
                row = groups.setdefault(key2, Counter())
                row["count"] += 1
                row["recoveredCorrectly"] += 1
                row["largestBound"] = max(
                    row["largestBound"], got["largestPossibleNumericalError"]
                )
                row["sourceIgnoredIntegerMismatches"] += (
                    round(got["trafficPrediction"]) != got["clocks"][2]
                )
    return groups


def run():
    switched = load(CLOCK / "switch-books.json.gz")["202"]
    sites = {int(h): s for h, s in switched["sites"].items()}
    c = Calibration(sites)
    k, at13, at47 = c.coefficients
    free, examples = raw_windows(c)
    return dict(
        creditsAt51From13And47=[str(Q(at13, k)), str(Q(at47, k))],
        calibratedThirdDonorResponse=str(c.third),
        maximumResidualPerHop=str(Q(c.max_residual, 3 * k * SCALE)),
        singleFlightSummary=free,
        witnesses=examples,
        sourceSwap=switch_windows(c, switched),
        fullSourcePanel=source_panel(c),
    )


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--record", action="store_true")
    args = parser.parse_args()
    if not __debug__:
        parser.error("Assertions required")
    raw = json.dumps(run(), indent=2) + "\n"
    path = HERE / "readings.json"
    if args.record:
        path.write_text(raw)
    assert path.read_text() == raw
    print(
        "Hidden 51 clocks and the third-donor control replay on the registered source menus."
    )
