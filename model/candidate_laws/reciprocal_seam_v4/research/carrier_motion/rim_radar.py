"""A transverse constraint and a support budget on the same Level 2 guide.
No exterior data enter the geometric comparison.
"""

import json
from math import acos, cos, log, pi, sin, sqrt

import numpy as np
from scipy.optimize import brentq

from . import end_history as h
from . import end_span as es
from . import registration as reg
from . import turn_survey as survey

HERE = reg.HERE
RHO = 31 / 32
V = 4 * pi * RHO**3 / 3
THRESHOLD = 11.5
PATHS = [survey.DATA, h.INPUT, HERE / "tap_join.json", HERE / "lap_record.json"]
PIVOT = 0.1


def shell(k):
    if k == 0:
        return RHO, 4 * pi * RHO**2
    root = sqrt(k)

    def volume(r):
        return pi * (2 * root * r - sin(2 * root * r)) / root**3

    r = brentq(lambda a: volume(a) - V, 0, pi / (2 * root))
    return r, 4 * pi * sin(root * r) ** 2 / k


def transverse(legs, k):
    a, b = legs
    if not k:
        return float((a - b) @ (a - b))
    l, m = np.linalg.norm(a), np.linalg.norm(b)
    z = sqrt(k)
    return (
        acos(cos(z * l) * cos(z * m) + sin(z * l) * sin(z * m) * (a @ b) / (l * m)) ** 2
        / k
    )


def contour(team):
    x = np.asarray(team["guide"])
    x = x - x[0]
    distances = np.linalg.norm(x, axis=1)
    legs = x[[2, 4]]
    targets = next(t for t in team["direct"] if t["pair"] == [291, 153])
    lo = targets["reading"] - targets["radius"]
    hi = targets["reading"] + targets["radius"]
    flat = transverse(legs, 0.0)
    check = transverse(legs, PIVOT)
    if not (check < lo < flat < hi):
        raise ValueError("Transverse discrimination")
    assert min(distances[1:]) > 0.99999
    r, area = shell(PIVOT)
    assert 3 * V < 0.99999 * THRESHOLD and area > THRESHOLD
    large, bad = shell(0.5)
    assert np.max(distances) * sqrt(0.5) < pi / 2
    visible = [i for i, d in enumerate(distances) if d > r]
    control = [i for i, d in enumerate(distances) if d > large]
    assert visible == [1, 2, 3, 4] and control == [2, 3, 4]
    return {
        "home": team["home"],
        "radial": distances.tolist(),
        "bearing_cosine": float(legs[0] @ legs[1] / (distances[2] * distances[4])),
        "held": [lo, hi],
        "flat_prediction": flat,
        "at_pivot": check,
        "at_control": transverse(legs, 0.5),
        "radius": [RHO, r],
        "proper_area": [area, shell(0)[1]],
        "visible": visible,
        "control_radius": large,
        "control_area": bad,
        "control_visible": control,
    }


def effects(U):
    # At the independently identified one-sweep mark, apply the 152
    # masks only in the delayed arm. The launch label was certain.
    v = np.linalg.matrix_power(U, 4)
    array = np.vstack([v, *(v * mask for mask in es.masks(0))])
    return h.coordinates(array.conj()[:, :, None] * array[:, None, :])


def forecast(home, side, scale, U, obs):
    site = side["material_home"]
    (mark,) = [k for k, t in side["field_writes"].items() if t == 4]
    assert side["material_sweeps"][mark] == 1
    rates = np.asarray(home["marks"][mark]) / scale
    basis = h.analysis(0 if site == 152 else 4, U)
    W = obs @ np.linalg.pinv(basis)
    err = abs(W).sum(axis=1) * 1e-10 + 2 * abs(W @ basis - obs).sum(axis=1) + 1e-10
    values = W @ rates
    if min(values - err) <= 0:
        raise ValueError("Unresolved joint word")
    return {
        "site": site,
        "mark": mark,
        "max_error": float(max(err)),
        "min_lower": float(min(values - err)),
        "rates": values.reshape(4, 20).tolist(),
    }


def completions(visible):
    words = {
        tuple(1 if x == i else 5 if x == j else 0 for x in visible) for i, j in h.PAIRS
    }
    return len(words)


def make():
    raw, prior, clock, old = [json.loads(p.read_bytes()) for p in PATHS]
    source, *_ = reg.source(2)
    assert all(
        d["source"][k] == v for d in (raw, prior, clock, old) for k, v in source.items()
    )
    graph = survey.circuit(raw["arcs"])
    surveys = [
        contour(survey.decode(raw["teams"][q], graph)[3]) for q in ("152", "153")
    ]
    U = h.after(h.layers(), 4)
    obs = effects(U)
    predictions = [
        forecast(prior["homes"][str(t["material_home"])], t, prior["scale"], U, obs)
        for t in clock["teams"]
    ]
    for item in predictions:
        rates = np.array(item["rates"])
        for t, mat in enumerate((rates[:1], rates[1:])):
            trial = old["followup"][t]
            actual = (
                np.array(trial["all_trials_153"][-1]) / old["units_per_probability"]
            )
            assert (
                abs(es.masks(4) @ mat.sum(axis=0) - actual).max()
                < 60 * item["max_error"] + 1e-10
            )
    count = completions(surveys[0]["visible"])
    changed = completions(surveys[0]["control_visible"])
    gain = old["written_gain_nats"]
    return {
        "source": source,
        "sha256": {p.name: reg.digest(p) for p in PATHS},
        "scope": "Level 2 inferred terminal labels on the registered guide. Proper-volume, radial and transverse metric interpretations are conditional.",
        "volume": V,
        "area_threshold": THRESHOLD,
        "max_radius_above_threshold": 3 * V / THRESHOLD,
        "surveys": surveys,
        "predictions": predictions,
        "order": [list(x) for x in h.PAIRS],
        "visible_extensions": count,
        "control_extensions": changed,
        "control_loss": log(count / changed),
        "interior_gain": gain,
        "all_trits_ceiling": log(3 * count),
        "reference_slack": log(3),
        "matched_Q": log(count),
        "min_slack_even_control": gain[0] - log(count / changed),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
