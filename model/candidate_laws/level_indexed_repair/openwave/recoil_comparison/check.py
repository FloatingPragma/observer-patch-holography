"""Exact counting controls and angular resolution for the published mass targets."""

from fractions import Fraction as F
from math import asin, degrees, sqrt
from pathlib import Path
import json

NATIVE = (
    Path(__file__).resolve().parents[2] / "experiments/particle_identification/"
    "photon/angular_aperture/work/pulse_mixture/readings.json"
)


def clicks(inverse_energies, shift, threshold):
    return F(
        sum(x + shift >= threshold for x in inverse_energies), len(inverse_energies)
    )


def angle(t):
    return degrees(2 * asin(sqrt(float(t) / 2)))


def main():
    incident = tuple(map(F, ("0.70", "0.75", "0.80", "0.85")))
    reference, target = F(1), F(4)
    low, probe, high = F(1, 5), F(1), F(1, 3)
    fractions = [
        clicks(incident, s, 1)
        for s in (low / reference, probe / target, high / reference)
    ]
    assert fractions == [F(1, 2), F(3, 4), 1]
    lower, upper = reference * probe / high, reference * probe / low
    assert (lower, upper) == (3, 5) and lower < target < upper
    # A new common incident spectrum and a new held angle can change the fractions.
    # Their order is predicted on every monotone soft-photon detector.
    held = (F(4, 5), F(17, 20), F(7, 8), F(9, 10))
    for cut in (F(1), F(51, 50), F(21, 20)):
        shifts = (F(1, 2) / upper, F(1, 2) / target, F(1, 2) / lower)
        counts = [clicks(held, s, cut) for s in shifts]
        assert counts == sorted(counts)
    assert [clicks(held, s, 1) for s in shifts] == [F(1, 4), F(1, 2), F(3, 4)]

    # Unresolved ties or a change of illumination do not identify a mass.
    assert clicks(incident, F(1, 5), 2) == clicks(incident, F(1, 3), 2) == 0
    equal_mean_beams = ((F(2), F(2)), (F(1), F(3)))
    assert {sum(p) / len(p) for p in equal_mean_beams} == {2}
    soft = [tuple(1 / e for e in beam) for beam in equal_mean_beams]
    assert [[clicks(q, F(1, 4), cut) for q in soft] for cut in (F(2, 3), F(1))] == [
        [F(1), F(1, 2)],
        [F(0), F(1, 2)],
    ]
    # Independent native task challenge: count both slots, including the dark one.
    for bank in json.loads(NATIVE.read_text()).values():
        assert bank["twoSingles"] == [0, 2, 2] and bank["blankAndDouble"] == [1, 1, 2]

    # Four predeclared reference settings force the two rounding bins only
    # when the required strict low/target/high rate contrasts are observed.
    for mass, a, b in (
        (F("938.3"), F("0.00054458"), F("0.00054462")),
        (F("939.6"), F("0.00054383"), F("0.00054387")),
    ):
        assert mass - F("0.05") < F("0.511") / b < F("0.511") / a < mass + F("0.05")

        low_angle = angle(F("0.511") / (mass + F("0.05")))
        high_angle = angle(F("0.511") / (mass - F("0.05")))
        print(
            f"{float(mass):.1f} MeV design: {low_angle:.9f} to {high_angle:.9f} degrees"
        )
    # One photon, distinct stationary targets, the same nonzero included angle.
    for n, k, wanted in ((12853, 7, F("938.3")), (11032, 6, F("939.6"))):
        a, b = F("0.511") * n / k, F("0.511") * (n + 1) / k
        assert wanted - F("0.05") < a < wanted < b < wanted + F("0.05")
        for t in (F(1), F(1, 127)):
            assert n * t / wanted < k * t / F("0.511") < (n + 1) * t / wanted
    print("Synthetic mass bracket (3, 5); held fractions 1/4, 1/2, 3/4.")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Enable assertions.")
    main()
