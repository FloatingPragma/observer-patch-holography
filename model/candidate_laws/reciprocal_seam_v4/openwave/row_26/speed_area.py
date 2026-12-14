"""Two dispersive ray surveys recover the first variation of V/R^3."""

from hashlib import sha256
import json
from math import log
from pathlib import Path

import numpy as np

from . import six_radii as s
from ..row_27 import dispersion_survey as probe

OUT = Path(__file__).with_suffix(".json")


def geometry(band):
    """Map (shape, radius, mean lapse, energy offset term) to (J',M')/baseline."""
    w, k, v, d = (band[x] for x in ("omega", "k", "speed", "elasticity"))
    q = np.array([0, 0, w, 1]) / (k * v)
    return np.array([[1, 0, 0, 0], [1, 1, -1, 0]]) + np.outer([-3, d - 2], q)


def shape_weights(a, b):
    """Input order j1,t1,j2,t2. No assumption on the two refractions."""
    d, e = a["elasticity"], b["elasticity"]
    if d == e:
        raise ValueError("distinct slopes of the group speed required")
    return np.array([d - 2, 3, 2 - e, -3]) / (d - e)


def read():
    six = json.loads(s.OUT.read_bytes())
    guide = json.loads(probe.OUT.read_bytes())
    assert six["chart"] == guide["chart"]
    assert sha256(s.OUT.read_bytes()).hexdigest() == guide["source_sha256"]
    bands = [r["calibration"] for r in guide["records"]]
    survey = np.vstack([geometry(b) for b in bands])
    solve = np.linalg.inv(survey[:4])
    weights = shape_weights(*bands[:2])
    assert np.allclose(solve[0], weights)
    angle_only = np.linalg.inv(survey[::2][:, [0, 2, 3]])
    forecast = survey[4:] @ solve
    volume = weights + 3 * solve[1]
    targets = {}
    # B' = 3H'/(2ηA) at flat reference. Report ηA B' and B'/κ separately.
    for name, r in six["trials"].items():
        m = np.asarray(r["moments"], float) / six["unit"]
        j = np.arange(1, 4)
        entropy = log(2) * m / (2400 * j)
        assert (
            max(abs(entropy - np.array(r["local_entropy_slopes"]) / six["unit"]))
            < 6e-11
        )
        targets[name] = dict(
            eta_A_shape=(1.5 * entropy).tolist(),
            shape_over_kappa=(3 * m / j**3).tolist(),
        )
    controls = {}
    for name, truth in {
        "flat_moving_rim": [0, 0.03, 0, 0],
        "lapse_only": [0, 0, 0.02, 0.004],
        "fixed_volume": [0.12, -0.04, 0.02, 0.004],
        "same_with_offset": [0.12, -0.04, 0.02, -0.009],
        "pure_offset": [0, 0, 0, 0.004],
    }.items():
        output = survey @ truth
        controls[name] = dict(
            input=truth,
            signals=output.tolist(),
            recovered=(solve @ output[:4]).tolist(),
            held=(forecast @ output[:4]).tolist(),
        )
    return dict(
        chart=six["chart"],
        guide_sha256=sha256(probe.OUT.read_bytes()).hexdigest(),
        wave_settings=bands,
        shape_weights=weights.tolist(),
        error_gains=dict(
            shape=float(abs(weights).sum()),
            volume=float(abs(volume).sum()),
            lapse=float(abs(solve[2]).sum()),
            offset=float(abs(solve[3]).sum()),
            angle_only_shape=float(abs(angle_only[0]).sum()),
            held=abs(forecast).sum(axis=1).tolist(),
        ),
        solve=solve.tolist(),
        volume_weights=volume.tolist(),
        angle_only=angle_only.tolist(),
        held_weights=forecast.tolist(),
        fixed_volume_if_stationary=targets,
        synthetic=controls,
        bias_per_relative_delay=float(
            3 / (bands[0]["elasticity"] - bands[1]["elasticity"])
        ),
        physical_survey=None,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
