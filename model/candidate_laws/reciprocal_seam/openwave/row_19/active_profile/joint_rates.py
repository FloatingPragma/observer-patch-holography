"""Compare unique herald labels with counts of two measured directional rates."""

import argparse
from collections import Counter
from fractions import Fraction as Q
from itertools import product
import json
from math import log
from pathlib import Path

HERE = Path(__file__).resolve().parent
SPEEDS = (Q(3, 5), Q(4, 5))
GAMMAS = (Q(5, 4), Q(5, 3))
N = 24


def record_laws(words):
    """A radial signed letter or both spare letters determine the herald."""
    sets = ((0,), (1, 2), (0, 1, 2), (1,), (2,))
    histograms = {}
    for selected in sets:
        hist = Counter()
        for word, count in zip(words, (7, 49, 49), strict=True):
            hist[tuple(word[i] for i in selected)] += count
        sizes = sorted(hist.values())
        full = 0 in selected or set(selected) == {1, 2}
        if sizes != ([7, 49, 49] if full else [49, 56]):
            raise ValueError("Changed partial channel")
        histograms["".join(map(str, selected))] = sizes
    return histograms


def independent_words(words, arm_counts):
    """Exact small pilot by enumeration of 3^T words at fixed launch times."""
    boundaries = max(arm_counts)
    counts = Counter()
    for letters in product(range(3), repeat=boundaries):
        observations = tuple(
            tuple(words[j][arm] for j in letters[:r])
            for arm, r in enumerate(arm_counts)
        )
        odds = 1
        for j in letters:
            odds *= (1, 7, 7)[j]
        counts[observations] += odds
    return -sum((v / 15**boundaries) * log(v / 15**boundaries) for v in counts.values())


def law(counts):
    """Unique complete, unique partial, and all-arrivals-required reports."""
    r, left, right = counts
    complete = max(r, min(left, right))
    partial = max(r, left, right) - complete
    return complete, partial, min(r, left, right)


def coincidence(n, radial, spare):
    """Compare independent arrival phases to one shared trigger phase."""
    phase_count = 4 * n
    if not 0 < max(radial, spare) <= phase_count:
        raise ValueError("Acquisition window saturated")
    matches = sum(
        i < radial and j < spare for i, j in product(range(phase_count), repeat=2)
    )
    locked = sum(i < radial and i < spare for i in range(phase_count))
    if matches != radial * spare or locked != min(radial, spare):
        raise ValueError("Wrong coincidences")

    # Blind phase register. A recorded herald has one of the 105 ordinary
    # mask weights, an omitted herald has its own no-contact symbol.
    def entropy(probability, x):
        cells = [
            1 - probability,
            probability * x,
            probability * (1 - x) / 2,
            probability * (1 - x) / 2,
        ]
        return -sum(q * log(q) for q in cells if q > 0)

    e = matches / phase_count**2
    step = 1e-6
    derivative = (entropy(e, 1 / 15 + step) - entropy(e, 1 / 15 - step)) / (2 * step)
    if abs(derivative - e * log(7)) > 1e-9:
        raise ValueError("Wrong coincidence entropy")
    return dict(
        phases_per_gate=phase_count,
        independent_matches=matches,
        shared_phase_matches=locked,
        normalized_fresh_slope=str(Q(matches, n * n)),
        normalized_locked_slope=str(Q(locked, n)),
    )


def channel(n, beta, gamma):
    if gamma**2 * (1 - beta**2) != 1:
        raise ValueError("Invalid boost")
    stats = []
    for sign in (-1, 1):
        radial = n * gamma * (1 + sign * beta)
        spare = n * gamma * (1 - sign * beta / 2)
        if radial.denominator != 1 or spare.denominator != 1:
            raise ValueError("Need complete sample intervals")
        counts = (int(radial), int(spare), int(spare))
        complete, partial, all_three = law(counts)
        if partial != 0:
            raise ValueError("Only a radial frame in this control")
        stats.append(
            dict(
                signed_intervals=counts,
                unique_complete=complete,
                joint_complete=all_three,
                second_column_only=int(spare),
                product_count=int(radial * spare),
                gate_control=coincidence(n, int(radial), int(spare)),
            )
        )
    gains = {
        k: Q(sum(r[k] for r in stats), 2 * (n**2 if k == "product_count" else n))
        for k in (
            "unique_complete",
            "joint_complete",
            "second_column_only",
            "product_count",
        )
    }
    if gains["product_count"] != gamma**2 * (1 - beta**2 / 2):
        raise ValueError("Incorrect gain on paired rates")
    if gains["product_count"] - gains["second_column_only"] != (gamma - 1) ** 2 / 2:
        raise ValueError("Wrong number-current gap")
    gap = {
        k: str(v - gains["product_count"])
        for k, v in gains.items()
        if k != "product_count"
    }
    return dict(
        beta=str(beta),
        baseline=n,
        counts=stats,
        gains={k: str(v) for k, v in gains.items()},
        entropy_minus_area_per_log7=gap,
    )


def carrier_comparison():
    """Use measured speeds and phase rate ratios as inputs for the protocol test."""
    raw = json.loads(
        (
            HERE.parents[1] / "row_26/free_attraction/doppler/measurements.json"
        ).read_text()
    )
    page = next(x for x in raw["pages"] if x["period"] == 4096)
    table = []
    for frame in page["frames"]:
        rates = frame["signal"]["rates"]
        beam_gain = frame["signal"]["gains"][0]
        recovered, strict, gate = 0.0, 0.0, 0.0
        partial_slope = -log(8 / 7) / (2 * log(7))
        # Rates are normalized by the launch reference flux. The large-window
        # limit drops at most one boundary symbol per channel.
        for row in rates:
            complete, partial, joint = law(row)
            recovered += (complete + partial_slope * partial) / 2
            strict += joint / 2
            gate += row[0] * (row[1] + row[2]) / 4
        if abs(beam_gain - gate) > 2e-7:
            raise ValueError("Recombined rate differs from the transmitted determinant")
        table.append(
            dict(
                direction=frame["direction"],
                speed=frame["speed"],
                measured_gain=beam_gain,
                recovered_slope=round(recovered, 8),
                joint_slope=round(strict, 8),
                fresh_coincidence_slope=round(gate, 8),
            )
        )
    if (
        len(table) != 6
        or min(
            abs(x["recovered_slope"] - x["measured_gain"])
            for x in table
            if x["direction"] == "radial"
        )
        < 0.5
    ):
        raise ValueError("Changed motion control")
    return table


def run():
    raw = json.loads((HERE / "held-wedge.json").read_text())
    messages = []
    for probe in raw["probes"]:
        words = [[int(x) for x in row["second"]] for row in probe["readings"]]
        if len({tuple(row["first"]) for row in probe["readings"]}) != 1:
            raise ValueError("The first column carries mask data")
        messages.append(record_laws(words))
    if any(r != messages[0] for r in messages):
        raise ValueError("Apertures disagree")
    H = log(15) - 14 * log(7) / 15
    partialH = log(15) - (8 * log(8) + 7 * log(7)) / 15
    for counts in product(range(5), repeat=3):
        complete, partial, _ = law(counts)
        measured = independent_words(words, counts)
        if abs(measured - complete * H - partial * partialH) > 1e-12:
            raise ValueError("Holding the observer records changed the entropy")
    return dict(
        source="held-wedge.json",
        receivers=[x["receiver"] for x in raw["probes"]],
        histograms=messages[0],
        small_prefix_tests=125,
        transmitted_rate_check=carrier_comparison(),
        controls=[channel(N, b, g) for b, g in zip(SPEEDS, GAMMAS, strict=True)],
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--verify", action="store_true")
    data = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if cli.parse_args().verify:
        if data != (HERE / "joint-rates.json").read_text():
            raise ValueError("Changed message test")
        print("Verified mask recovery, 125 prefix comparisons and both rate controls")
    else:
        print(data, end="")
