"""Same-sphere test of a common rate from disjoint instruments."""

from fractions import Fraction as Q
import json

from .rate_disks import GROUPS, SEEDS, oscillator, pulse, run
from .rate_reader import apply, continuation, cosine, polynomial, shortest, slopes


def evaluate(s, words, group, control):
    source, ref, clock = group
    wave = oscillator(s, clock, words)
    c = cosine(wave[:4])
    forecast = continuation(wave[:3], c, 12)
    q = -3 / c
    # Freeze all expectations before looking at the pulse and reference.
    x_values = (0, 6, 1, 5, 3)
    expected = [polynomial(q, x, 15) for x in x_values]
    other = 3 if q != 3 else 4
    false = continuation(wave[:3], Q(-3, other), 12)
    launch, profiles = pulse(s, source, ref, words, control)
    field, *_, xx, xy, yy, u, v, w = profiles
    # An independent pulse calibration, with no phase input from the other disk.
    pulse_c = cosine(field[:4])
    slow, fast = slopes(pulse_c, field, xx)
    if pulse_c != c:
        raise ValueError("The disjoint phase and pulse estimates disagree")
    recurrence = shortest(profiles[4][:12])
    return dict(
        centres=list(group),
        launch=int(launch),
        cosine=str(c),
        series=list(map(str, wave)),
        later=sum(a == b for a, b in zip(wave[4:], forecast[4:], strict=True)),
        other_later=sum(a == b for a, b in zip(wave[4:], false[4:], strict=True)),
        channels=[
            sum(a == b for a, b in zip(actual, f, strict=True))
            for actual, (f, _) in zip(profiles[:5], expected, strict=True)
        ],
        moments=sum(
            3 * a == -6 * b == 3 * d == v
            for a, b, d, v in zip(xx, xy, yy, expected[0][1], strict=True)
        ),
        complementary=sum(
            -3 * a == 6 * b == -3 * d == g
            for a, b, d, g in zip(u, v, w, expected[1][1], strict=True)
        ),
        speed_squared=str(slow),
        other_squared=str(fast),
        recurrence=list(map(str, recurrence)),
        remaining=sum(x == 0 for x in apply(profiles[4], recurrence)[-3:]),
    )


def collect(control):
    if not __debug__:
        raise RuntimeError("Enable execution checks")
    result = []
    for seed in SEEDS:
        s, words, row = run(seed, control)
        row["reports"] = [evaluate(s, words, g, control) for g in GROUPS]
        result.append(row)
    return result


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("--hinge", action="store_true")
    print(json.dumps(collect(parser.parse_args().hinge), indent=2))
