"""Predict a tilted round-trip delay and a bearing from radial trials and shell work."""

from hashlib import sha256
import json
from math import log, pi, sqrt
from pathlib import Path

from scipy.integrate import quad

from ..row_26 import shell_action

OUT = Path(__file__).with_suffix(".json")
UNIT = 10**12
# Flat reference ray with impact length L. First half-echo time, then azimuth.
END = (3 / sqrt(8), 1 / (3 * sqrt(8)))


def integrate(f, stop=3):
    return quad(f, 2, stop, epsabs=1e-13, epsrel=1e-13)[0]


def radial(t, n):
    """Mean scores from radial trials at uniform x in (2,3), including all signs."""
    return (
        integrate(lambda x: x * (2 * t(x) - x * n(x)) / 9),
        integrate(lambda x: (t(x) + x * n(x)) / (x * x - 1) ** 1.5),
        integrate(lambda x: (2 - 1 / x**2) * (t(x) + x * n(x)) / (x * x - 1) ** 1.5),
    )


def forecast(mu, scores, outer_clock):
    offset, t, angle = scores
    direct = 5 * mu / 18 + offset
    azimuth = END[1] * direct + angle
    return {
        "radial": direct,
        "tilted": END[0] * direct + t,
        "azimuth": azimuth,
        "bend": azimuth + outer_clock / sqrt(8),
    }


def perturb(x):
    return 3 * (x - 2) ** 2 * (3 - x) ** 2 * (5 - 2 * x) / x**2


def control(d):
    # Both controls have mu=1, identical radial times and zero outer clock change.
    def t(x):
        return log(x / 2) + 160 * integrate(perturb, x)

    scores = radial(t, lambda x: (d - 160) * perturb(x))
    return {
        "scores": [round(v * UNIT) for v in scores],
        **{k: round(v * UNIT) for k, v in forecast(1, scores, 0).items()},
    }


def read():
    raw = shell_action.OUT.read_bytes()
    data = json.loads(raw)
    assert data["chart"]["holders"] == [291, 290, 481, 483, 480]
    shells = {p: row["shell"] for p, row in data["pulse"].items()}
    shells["matched"] = data["other_shell"]["matched"]
    unit = data["unit"]
    return {
        "shell_sha256": sha256(raw).hexdigest(),
        "chart": data["chart"],
        "unit": UNIT,
        "eta_L2_times_residual": {
            key: round(UNIT * c / (unit * 72 * pi)) for key, c in shells.items()
        },
        "ratio_290_over_480": round(UNIT * shells["290"] / shells["480"]),
        "synthetic_per_mu": {str(d): control(d) for d in (-30, 30)},
        "surveyed_radial_scores": None,
        "observed_tilted_delay": None,
        "observed_bearing": None,
    }


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
