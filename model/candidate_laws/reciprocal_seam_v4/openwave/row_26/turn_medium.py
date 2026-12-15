"""Remove variations of both coefficients of the measured v4 wave.

All geometry controls below are synthetic. The rates, currents and spatial
fringes are local simulated readouts of the registered ten-holder guide.
"""

from math import acos, atan2, cos, sin, sqrt
import json
from pathlib import Path
import numpy as np

from . import turn_pitch as t

OUT = Path(__file__).with_suffix(".json")
PITCHES = (0.2, 1.0, 2.4, 3.0, 1.7)
waves = t.waves


def reading(s, ix, k, c, p):
    def pair(sigma):
        return dict(
            **waves.rates(s, ix, sigma * k), hits=t.launch(s, ix, sigma * k, sigma)
        )

    arms = [pair(sigma) for sigma in (1, -1)]
    for sigma, a in zip((1, -1), arms, strict=True):
        x, y = [5 * q - 1 for q in a["fringes"]]
        h = sigma * atan2(y, x)
        u, v = a["hits"]
        speed = 5 * (v[1] - u[1])
        freq = acos(sqrt((5 * sum(a["returns"][0]) - 1) / 2))
        assert 0 < freq < np.pi / 2
        assert abs(h - k) < 1e-12 and abs(c - p * (1 - cos(h)) - cos(freq)) < 1e-10
        assert abs(speed - p * sin(h) / sin(freq)) < 1e-10
        assert abs(5 * sum(a["returns"][1]) - 1 - 2 * cos(2 * freq) ** 2) < 1e-11
    return dict(k=k, omega=freq, v=speed, pair=arms)


def design(k, c, p):
    k = np.asarray(k)
    x = 1 - np.cos(k)
    om = np.arccos(c - p * x)
    j = k * np.sin(k)
    return np.column_stack((-np.ones_like(k), om * np.sin(om) / (p * j), 1 / j, x / j))


def controls(c, p):
    a = design(PITCHES, c, p)
    b = np.linalg.inv(a[:4])
    # A detector fitted to the first three readings alone misses a spatial
    # coefficient change of one. The last two bearings are held out.
    u = np.linalg.solve(a[:3, 1:], -a[:3, 0])
    du = np.r_[1, u]
    assert np.max(abs((a @ du)[:3])) < 1e-11
    assert abs((a @ du)[3]) > 0.1
    # Absolute errors on all four bearings, with the calibration held fixed.
    gains = np.abs(b).sum(axis=1)
    predict = a[-1] @ b
    assert np.max(abs(b @ a[:4] - np.eye(4))) < 1e-12
    return dict(
        gains=gains.tolist(),
        three_blind=du.tolist(),
        angle_shifts=(a @ du).tolist(),
        predict=predict.tolist(),
        hold_gain=float(abs(predict).sum()),
    )


def report():
    data = json.loads(Path(waves.__file__).with_suffix(".json").read_bytes())
    links = waves.wiring(False)
    assert data["manifest_sha256"] == waves.step.PIN
    runs = []
    for setting in data["charged"]:
        f = setting["f"]
        s, ix, ext = waves.short.alternating(links, f, waves.PATH)
        assert ext == setting["external"]
        c = sqrt((5 * sum(setting["records"][0]["returns"][0]) - 1) / 2)
        p = setting["transfer"]
        runs.append(
            dict(
                field=f,
                c=c,
                p=p,
                rates=[reading(s, ix, k, c, p) for k in PITCHES],
                controls=controls(c, p),
            )
        )
    return dict(
        manifest_sha256=waves.step.PIN,
        holders=list(waves.PATH),
        runs=runs,
        geometry_slopes=None,
        clock_transfer=None,
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
