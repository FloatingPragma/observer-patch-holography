"""Replace the shared SWAP comparison by a fair mark on the same enrolled seam."""

import argparse
import math

import numpy as np

from copies import BASE, DIRECTION, MOVED, PAIRS, settings
from review import receipt


def run():
    _, native, _ = settings()
    rng = np.random.default_rng(190929003)
    n = 2**26
    # Check both comparisons on the same four line pairs, then use independent
    # arms for the intervention. Every signed two-port action keeps its line.
    gates = {}
    for name, probabilities in (("native", native), ("fair", np.full(4, 0.5))):
        calibration = rng.binomial(n, probabilities)
        # 8 binomial calibrations and 2 laws x 2 arms x 3 bounded means.
        eps = math.sqrt(math.log(2 * 20 / 0.01) / (2 * n))
        assert np.max(abs(calibration / n - probabilities)) <= eps
        arms = []
        for t in (-MOVED, MOVED):
            records = []
            for idx, count in enumerate(rng.multinomial(n, BASE + t * DIRECTION)):
                booked = rng.binomial(count, probabilities[idx])
                records.append([int(count - booked), int(booked)])
            # Both gates preserve the signed action on the reading eigenlines.
            # The fair gate has no normalized log-likelihood remainder on any word.
            collar = -math.log(2) * sum(records[2]) / n if name == "native" else 0.0
            action = (
                sum(pair[1] * (sum(lines) - 2) for pair, lines in zip(records, PAIRS))
                / n
            )
            second = (
                sum(
                    pair[1] * (sum(lines) - 2) ** 2
                    for pair, lines in zip(records, PAIRS)
                )
                / n
            )
            variance = second - action**2
            assert abs(action + 1 / 6) <= 2 * eps
            assert abs(second - (0.25 + t + 1 / 36)) <= eps
            expect_collar = -math.log(2) * (2 / 9 - t) if name == "native" else 0.0
            assert abs(collar - expect_collar) <= math.log(2) * eps
            arms.append(
                dict(
                    transfer=t,
                    counts_positive_negative=records,
                    collar=collar,
                    action=action,
                    variance=variance,
                )
            )
        gates[name] = dict(
            calibration_negative=calibration.tolist(),
            arms=arms,
            delta_collar=arms[1]["collar"] - arms[0]["collar"],
            delta_variance=arms[1]["variance"] - arms[0]["variance"],
        )
    return dict(n=n, seed=190929003, gates=gates, simultaneous_mean_unit_radius=eps)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--write", action="store_true")
    x = run()
    receipt("mark-control.json", x, cli.parse_args().write)
    for gate, panel in x["gates"].items():
        print(
            gate,
            "collar",
            panel["delta_collar"],
            "signed-action variance",
            panel["delta_variance"],
        )
