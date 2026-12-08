"""Infer a spherical source baseline from one known increment and predict other observers' stamps."""

import argparse
from collections import Counter
from fractions import Fraction as Q
import json

from mpmath import iv

from weigh import HERE, bounds, number, intersect, interior, source


def collar_increment():
    specimens = json.loads(source.source("publication.json.gz"))["specimens"]
    (specimen,) = [
        x for x in specimens if (x["cells"], x["width"], x["seed"]) == (80, 3, 31)
    ]
    words = Counter(
        zip(specimen["moving_public"], specimen["home_public"], strict=True)
    )
    return Q(
        words[1, 1], sum(words.values())
    )  # Only the change in registered source units.


def length(arm):
    shell_readings = [interior(s["acquisition"])[0] for s in arm.values()]
    return intersect(shell_readings) / number(Q(7, 64))


def ratio_at(r1, r2, mu):
    return iv.sqrt((1 - 2 * mu / number(r1)) / (1 - 2 * mu / number(r2)))


def check_clocks(record, mu):
    forward, reverse = record["forward"], record["reverse"]
    r1, r2 = map(Q, forward["radii"])
    predicted = ratio_at(r1, r2, mu)

    def lapse(observations):
        spans = []
        for name in ("emitted_bins", "received_bins"):
            start, stop = observations[name]
            spans.append(iv.mpf([stop - start - 2, stop - start + 2]))
        return spans[0] / spans[1]

    recorded = intersect([lapse(forward), 1 / lapse(reverse)])
    intersect([predicted, recorded])
    # Independent angle ratio from null-impact-parameter conservation on this exterior.
    allowance = iv.mpf(["-1e-8", "1e-8"])
    sin_inner = iv.sin(number(str(reverse["receiver_bearing_radians"])) + allowance)
    sin_outer = iv.sin(number(str(forward["receiver_bearing_radians"])) + allowance)
    angular = number(r1 / r2) * sin_inner / sin_outer
    intersect([predicted, angular])
    return dict(
        radii=[float(r1), float(r2)],
        predicted_ratio=bounds(predicted),
        reciprocal_clock_ratio=bounds(recorded),
        two_bearing_ratio=bounds(angular),
    )


def run():
    iv.dps = 60
    arms = json.loads(source.source("null_beam.json.gz"))["stocks"]
    exterior = json.loads(source.source("dust-clocks.json.gz"))["readings"]
    delta = number(collar_increment())
    measured = {arm: length(series) for arm, series in arms.items()}
    base, loaded = measured["ordinary"], measured["held"]
    gain = (loaded - base) / delta
    assert gain.a > 0
    baseline = base / gain
    # The weights for ordinary and held stocks are withheld until after this inversion.
    observed = source.source_masses()
    assert (
        number(observed["ordinary"]) in baseline
        and number(observed["held"]) in baseline + delta
    )
    # Hold the calibrated gain fixed. Predict the geometric consequence of changing
    # the coupling or hiding the extra material from just the work pointer.
    checks = {}
    for arm, weight in (("half_collar_force", Q(1, 2)), ("blind_collar_work", Q(1))):
        ratio = (measured[arm] - base) / (loaded - base)
        assert number(weight) in ratio and 0 not in ratio
        assert (1 not in ratio) if weight == Q(1, 2) else (number(Q(1, 2)) not in ratio)
        checks[arm] = bounds(ratio)
    clocks = {
        arm: check_clocks(exterior[arm]["unequal"], gain * number(observed[arm]))
        for arm in ("blank", "ordinary", "held")
    }
    return dict(
        source_increment=str(collar_increment()),
        gain_from_increment=bounds(gain),
        baseline_without_mass_anchor=bounds(baseline),
        augmented_mass=bounds(baseline + delta),
        independent_baseline_tally=str(observed["ordinary"]),
        independent_augmented_tally=str(observed["held"]),
        shell_control_relative_increments=checks,
        exterior=clocks,
        inputs=source.HASHES,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    output = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    destination = HERE / "transfer.json"
    if args.verify:
        assert destination.read_text() == output
    else:
        destination.write_text(output)
    print(output)
