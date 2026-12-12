"""Exchange energy, calibrated recoil and unfiltered acceleration for four stocks."""

import argparse
import json

import numpy as np

from ....receipts import matches
from ..band_drift.measure import clean
from ..band_drift.smooth import smooth
from ..boundary import KAPPA
from ..band_drift.band import develop
from .sample import HERE, Survey, calibration, geometry

GAP = 33 / 2
ETA = 1 / (2 * GAP)
Z = 1 + 6 * ETA**2


def response(row, local, delta=None):
    def overlap(key):
        return np.exp(-int(not local) * np.asarray(row[key]) / (4 * KAPPA))

    F = overlap("single")
    J = overlap("corner")
    gain = ETA * sum(F) / Z
    baseline = 52.5 + 6 * ETA**2 * GAP / Z
    charge_norm = 3 + ETA**2 * (6 if local else sum(row["resistance"])) / Z
    values = dict(
        material_low=baseline - gain,
        material_high=baseline + gain,
        phase_gap=2 * gain,
        electric_squared=charge_norm,
        connected_floor=1 - (baseline + gain - 48) / 16,
    )
    if delta is not None:
        d = delta[:, 1]
        force = GAP * ETA * (F @ d) / (4 * Z)
        corner = ETA**2 * (J @ (d[::2] + d[1::2])) / (8 * Z)
        values.update(
            radial_mobility=ETA * (F @ d**2) / (16 * Z),
            inward=force + corner,
            single=force,
            corner=corner,
            reversed_inward=-force + corner,
        )
    return values


def limit():
    c = smooth()
    a, d = c["A"], c["D"]
    t, h = [c["limits"]["colour"][k] for k in ("flat_hop", "h")]
    single = GAP * ETA * t * h * (-d + a / 2) / (4 * Z)
    corner = ETA**2 * t**3 * h * (-3 * (a + 6 * d) / 8) / (8 * Z)
    return dict(
        single=single,
        corner=corner,
        inward=single + corner,
        radial_mobility=ETA * t / (16 * Z),
        phase_gap=12 * ETA * t / Z,
    )


def readings(samples):
    s = Survey(4)
    pos, _ = develop(s)
    out = {}
    for face, rows in samples.items():
        vals = dict(min_hops=min(r["hops"] for r in rows))
        for local in [True, False]:
            readings = [
                response(
                    row, local, None if face == "0" else geometry(s, row["owner"], pos)
                )
                for row in rows
            ]
            vals["swaps" if local else "minimum"] = {
                k: float(np.mean([r[k] for r in readings])) for k in readings[0]
            }
        out[face] = vals
    return clean(dict(faces=out, minimum_asymptotic=limit()))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    args = p.parse_args()
    data = json.loads((HERE / "samples.json").read_text())
    if args.verify:
        assert matches(HERE / "samples.json", clean(calibration()))
    result = readings(data["samples"])
    if args.verify:
        assert matches(HERE / "readings.json", result)
        print("Verified field calibration and release predictions.")
    else:
        print(json.dumps(result, indent=2))
