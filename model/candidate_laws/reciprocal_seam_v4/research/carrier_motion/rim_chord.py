"""Recover enclosure area from a terminal colour and short chord bounds.

One fixed arm, 152 to 288, from the two Level 2 frame surveys. The trial
boundary and translated questions are supplied. No tag is tracked between
the two appointments. A separate spheroid tests direction dependence.
"""

import json
from math import dist, log, pi, sqrt

from scipy.integrate import quad

from . import registration

HERE = registration.HERE
VOLUME = 32 * pi / 3
RHO = 1.5  # supplied lower bound on chord length / (twice incidence cosine)


def interval(p, error, d, dr, volume, rho):
    """Enclose area. No radius, transverse area or curvature is passed."""
    a, b = d - dr, d + dr
    if not (0 < a <= b <= 2 * rho and volume > 0 and 0 <= p <= 1 and error >= 0):
        raise ValueError("Unresolved arm or missing chord calibration")
    fraction = 1 - b**2 / (12 * rho**2)
    return [
        4 * volume * max(0, p - error) / b,
        4 * volume * min(1, p + error) / (a * fraction),
    ]


def spheroid(c=1.0, d=1.0):
    """Equal-volume oblate control. Integrate over the measured direction.

    Scale an interior point to the unit ball. For polar cosine z the
    step has scaled length d*m. If s is the scaled half chord, its
    interior density is 3s^2. Uniform longitudinal position makes the
    probability of an exterior endpoint min(1, d*m/(2s)).
    """
    a = sqrt(8 / c)
    if not (0 < d < 2 * min(a, c)):
        raise ValueError("Choose a resolved test step")

    def m(z):
        return sqrt((1 - z * z) / a**2 + z**2 / c**2)

    def rate(z, weight):
        def longitudinal(s):
            chord = 2 * s / m(z)
            return 3 * s**2 * min(1, d / chord) / (min(d, chord) if weight else d)

        return quad(longitudinal, 0, 1, points=[d * m(z) / 2], epsabs=1e-12)[0]

    def infer(weight):
        return 4 * VOLUME * quad(lambda z: rate(z, weight), 0, 1, epsabs=1e-12)[0]

    # Independent transverse area element of the surface of revolution.
    transverse = 4 * pi * a * quad(lambda u: sqrt(c**2 + (a**2 - c**2) * u**2), 0, 1)[0]
    return {
        "scope": "Supplied flat spheroid. Expected rates, independent of the material guide.",
        "semiaxes": [a, a, c],
        "arm": d,
        "area_from_short_chord_correction": infer(True),
        "area_from_transverse_integral": transverse,
        "ignoring_short_chords": infer(False),
        "only_polar_flights_even_after_correction": 4 * VOLUME * rate(1, True),
    }


def make():
    pos, scan = [HERE / f"rim_{n}.json" for n in ("positions", "sphere")]
    frame, record = (json.loads(f.read_bytes()) for f in (pos, scan))
    for key, value in frame["source"].items():
        assert value == record["source"][key]
    assert frame["readings_sha256"] == record["inputs_sha256"]["rim_readings.json"]
    assert tuple(registration.GUIDE[:2]) == (152, 288)
    teams = []
    for panel, obs, stations, dr in zip(
        frame["panels"],
        record["scan"]["teams"],
        record["registered"],
        record["receiver_allowances"],
        strict=True,
    ):
        d = dist(*panel["guide"][:2])
        p = obs["fraction"][0]
        eps = record["scan"]["simultaneous_sampling_allowance"] + obs["band_mass"][0]
        teams.append(
            {
                "home": panel["home"],
                "length": d,
                "length_allowance": dr,
                "exterior_rate": p,
                "exterior_rate_allowance": eps,
                "mean_log_count": log(3) * p,
                "area_bounds": interval(p, eps, d, dr, VOLUME, RHO),
                "false_area_lower_if_equal_holder_weights": interval(
                    stations["unweighted"][0], 0, d, dr, VOLUME, RHO
                )[0],
            }
        )
    return {
        "scope": "2b. Material questions conditional on 152 to 288. A round Euclidean scan has the same law for every orientation. The volume, chord bound and translated sampling law are supplied. No proper-length claim.",
        "source": record["source"],
        "inputs_sha256": {f.name: registration.digest(f) for f in (pos, scan)},
        "volume": VOLUME,
        "chord_ratio_lower": RHO,
        "risk_if_iid": record["scan"]["risk_if_iid"],
        "teams": teams,
        "opened_area": 16 * pi,
        "nonround_control": spheroid(),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
