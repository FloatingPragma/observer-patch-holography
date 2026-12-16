"""A terminal correlation predicts an independent electric pilot during one split charge visit."""

import json
from math import pi, sqrt
from pathlib import Path

import numpy as np
from scipy.special import roots_hermitenorm

from ..joint_field import first as f

OUT = Path(__file__).with_suffix(".json")
REMOTE = (20, 78)
OTHER = (6, 20)
WEIGHT = 22 / 465


def calibration():
    """The Level 1 impulse bank and the supplied stationary field."""
    chart = f.source.sphere_chart(
        f"level1-seed{f.source.SEED}", "registered", *f.source.archive(1)
    )
    s, j, i = (chart.index[link] for link in (f.LINK, f.HOME, REMOTE))
    h = chart.index[OTHER]
    matrix = f.bank(chart)
    sigma = f.gaussian(matrix)
    cross = sigma - matrix @ sigma / 2
    _, _, face, pilot = f.prepare(chart)
    assert face == 0 and pilot[i] == 0 and pilot[s] == 1
    assert abs(matrix[i, s]) < 1e-14 and abs(cross[i, s]) > 0.6
    direct = pilot - 3 * (matrix @ pilot) + matrix @ (matrix @ pilot)
    held = matrix @ matrix[:, s]
    return dict(
        variance=float(sigma[s, s]),
        auxiliary=float(sigma[i, i]),
        cross=float(cross[i, s]),
        near=float(matrix[j, s]),
        delayed=float(held[h] - WEIGHT * held[i]),
        parked_two=direct[[h, i]].tolist(),
        parked_gain=float(direct[h] - WEIGHT * direct[i]),
        parked_first=(pilot - matrix @ pilot)[[h, i]].tolist(),
        impulse_two=held[[h, i]].tolist(),
    )


def unpiloted(data, arm):
    """Terminal sign/field means at both active and parked settings, grouped by Z."""
    q, w = roots_hermitenorm(36)
    w = w / sqrt(2 * pi)
    z = sqrt(data["auxiliary"]) * q
    cov = data["cross"]
    var = data["variance"] - cov**2 / data["auxiliary"]
    x = -f.J / 2 + z[:, None] * cov / data["auxiliary"] + sqrt(var) * q[None, :]
    delta = np.einsum("iab,a->ib", f.analytical(x, arm), w)
    delta[:, 1] *= -f.J * data["near"]
    return z, w, delta


def forecast(data, z, w, delta, u):
    """Unpiloted same-stop joint measurement. A centered score for the derivative."""
    v, d = data["auxiliary"], data["cross"]
    score = z / d if u is None else np.exp(u * z / d - u * u * v / (2 * d * d))
    change, home = (w * score) @ delta
    delayed = -data["delayed"] * home / data["near"]
    return np.array([change, home, delayed])


def direct(data, arm, u):
    """Separate driven contact predictions, evaluating the exponential and its derivative."""
    p, t = f.compare(-f.J / 2 + u, data["variance"], arm)
    gains = np.array(data["parked_two"])
    electric = u * gains + f.J * t * np.array(data["impulse_two"])
    return np.array([p, -f.J * data["near"] * t, electric[0] - WEIGHT * electric[1]])


def report():
    data = calibration()
    rows = []
    for arm in ("strict", "plus"):
        z, w, delta = unpiloted(data, arm)
        pilots = []
        for u in (-0.5, 0, 0.5):
            pilots.append(
                dict(
                    u=u,
                    prediction=forecast(data, z, w, delta, u).tolist(),
                    driven=direct(data, arm, u).tolist(),
                )
            )
        rows.append(
            dict(
                arm=arm,
                terminal_covariances=((w * z) @ delta).tolist(),
                slopes=forecast(data, z, w, delta, None).tolist(),
                finite=pilots,
            )
        )
    return dict(
        scope="Level 1 supplied split action. Live minus parked. Unit electric displacement.",
        columns=[
            "lower at 11",
            "0 to 3, first",
            "6 to 20 minus 22/465 of 20 to 78, second",
        ],
        calibration=data,
        comparisons=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2, allow_nan=False))
