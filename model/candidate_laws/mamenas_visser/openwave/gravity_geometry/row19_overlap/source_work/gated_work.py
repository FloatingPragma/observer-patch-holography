"""Pay actual retained clock energy under three prospective observer-controlled connections."""

import argparse
import json
import math

import numpy as np
from scipy.stats import binom

from laboratory import HERE, branch_test, digest, registrations, save

TRIALS = 2**21
GATES = ("always", "both_middle", "middle_circular", "turn_disabled", "separate")
LINES = ((0, 1), (0, 2), (1, 1), (1, 2))


def levels_and_price():
    clock = json.loads(
        (HERE.parent.parent / "native_signal/cap-meter.json").read_bytes()
    )["local_clocks"]
    return [x["gap"] for x in clock], [x["gap_interval"] for x in clock]


def run():
    frames, modes, _ = registrations()
    point, cal = levels_and_price()
    edge = (0, 5)
    instrument = {}
    for tag, r, t in [
        ("retained", True, True),
        ("separate", False, True),
        ("turn_disabled", True, False),
    ]:
        instrument[tag] = [branch_test(edge, modes, z, t, r).ravel() for z in modes.T]
    # Equality of labels follows from the literal twelve projectors on the
    # actual input line, before any routing decision or energy measurement.
    ptag = []
    for z in modes.T:
        p = sum(
            np.sum(abs(z @ basis.conj()) ** 2 * abs(z @ basis) ** 2) / 4
            for basis in frames
        )
        ptag.append(float(binom.sf(192, 512, p)))
    labs = []
    width = 4 * math.sqrt(math.log(2 * 20 / 0.01) / (2 * TRIALS))
    for seed in (19190507, 19190508):
        arms = []
        for arm in (0, 1):
            rng = np.random.default_rng([seed, arm])
            t = (-1, 1)[arm] / 24
            words = rng.multinomial(
                TRIALS, np.array([4, 2, 2, 1]) / 9 + t * np.array([1, -1, -1, 1])
            )
            r = []
            means = {g: [0, 0] for g in GATES}
            for w, n in enumerate(words):
                i, j = LINES[w]
                pa, pb = ptag[i], ptag[j]
                obs = rng.multinomial(n, np.outer([1 - pa, pa], [1 - pb, pb]).ravel())
                tagrows = []
                for hh, count in enumerate(obs):
                    a, b = divmod(hh, 2)
                    by = {}
                    for g in GATES:
                        connected = (
                            g in ("always", "turn_disabled")
                            or (g == "both_middle" and a and b)
                            or (g == "middle_circular" and a and not b)
                        )
                        key = (
                            "turn_disabled"
                            if g == "turn_disabled"
                            else ("retained" if connected else "separate")
                        )
                        p = np.outer(instrument[key][i], instrument[key][j]).ravel()
                        draws = rng.multinomial(count, p / p.sum())
                        nz = np.flatnonzero(draws)
                        for flat in nz:
                            left, right = divmod(int(flat), 18)
                            assert (left % 9) // 3 + left % 3 == i and (
                                right % 9
                            ) // 3 + right % 3 == j
                            means[g][0] += int(draws[flat]) * (left % 3)
                            means[g][1] += int(draws[flat]) * (right % 3)
                        by[g] = {
                            "open": bool(connected),
                            "two_sign_source_sink_counts": [
                                [int(k), int(draws[k])] for k in nz
                            ],
                        }
                    tagrows.append(
                        {"tag_reading": hh, "starts": int(count), "instruments": by}
                    )
                r.append({"source_word": w, "starts": int(n), "tag_splits": tagrows})
            arms.append({"word_disposition": r, "sink_level_sums": means})
        diffs = {}
        for g in GATES:
            a, b = [obs["sink_level_sums"][g] for obs in arms]
            delta = (sum(b) - sum(a)) / TRIALS
            # Separate endpoint calibration: allow a conservative total shift
            # from unequal measured gap scales, since any mean level is ≤2.
            gap = (point[0] + point[1]) / 2
            price_spread = sum(
                2 * max(abs(low - gap), abs(high - gap)) for low, high in cal
            )
            bias = 12 * math.exp(-16)
            margin = gap * (2 * width + bias) + price_spread
            target = {
                "always": 0,
                "both_middle": -1 / 12,
                "middle_circular": 1 / 8,
                "turn_disabled": 0,
                "separate": 0,
            }[g]
            assert delta - 2 * width - bias <= target <= delta + 2 * width + bias
            diffs[g] = {
                "level_difference": delta,
                "ordinary_clock_energy": delta * gap,
                "interval": [delta * gap - margin, delta * gap + margin],
            }
        labs.append({"seed": seed, "arms": arms, "high_minus_low": diffs})
    return {
        "design_sha256": digest(HERE / "GATED_WORK.md"),
        "n": TRIALS,
        "tag_probability_from_lower_middle_upper": ptag,
        "positive_local_prices": point,
        "ordinary_price_intervals": cal,
        "joint_coverage_at_least": 0.98,
        "flat_outcome": "18*(9*minusA+3*sourceA+sinkA) + 9*minusB+3*sourceB+sinkB",
        "labs": labs,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    r = run()
    save("paid-energy.json", r, cli.parse_args().write)
    for lab in r["labs"]:
        print(lab["seed"], lab["high_minus_low"])
