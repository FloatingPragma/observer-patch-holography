"""Does the fourth release follow the earlier local or common electric shift?"""

import json

import numpy as np

from . import beam_seam as beam
from . import seam_star as s
from . import seam_star_one as one
from .registration import HERE, digest

SOURCE = HERE / "seam_cross_signs.json"
KEYS = [(0, 0, 0), (1, 0, 0), (2, -3, 2), (3, -3, 2)]


def pilot_response():
    tours = json.loads(s.sr.INPUT.read_bytes())["tours"]
    records = beam.moments(*beam.geometry(tours)) @ beam.Q.T
    if np.any(records[:3]):
        raise ValueError("Pilot reaches an active entrance")
    numerator = -(records[3] @ np.array(KEYS).T).T
    assert np.all(numerator % 144 == 0)
    return numerator // 144


def register(panel):
    cal = panel["clock"]["passive"]
    tick = s.sr.ct.difference(cal[1], cal[0])
    times = [3, 4]
    table = {tuple(x["word"]): x for x in panel["records"]}
    for r in table.values():
        for v, n in zip(r["marks"], times, strict=True):
            w = s.sr.ct.difference(v, cal[0]) / tick
            if not n - 0.5 < w.lo <= n <= w.hi < n + 0.5:
                raise ValueError("Clock")
    return [table[key] for key in KEYS]


def analyse(data, reference):
    panels = data["panels"]
    assert [h["home"] for h in panels] == [h["home"] for h in reference["panels"]]
    p, k = map(register, panels)
    num = pilot_response()
    earlier = np.stack(
        [
            np.r_[
                s.contrast([p[0]["earlier"], x["earlier"]]),
                s.contrast([k[0]["earlier"], y["earlier"]]),
            ]
            for x, y in zip(p, k, strict=True)
        ]
    )
    fit = np.max(abs(earlier - np.column_stack((num, -num[:, 2])) / 8748))
    if fit > 2 * s.EPS:
        raise ValueError("Third stop")

    b, err = one.calibrate(*reference["panels"])
    q = np.stack(
        [
            b @ s.contrast(y["current"]) - s.contrast(x["current"])
            for x, y in zip(p, k, strict=True)
        ]
    )
    radii = np.array(err, float)
    # For fixed fourth arm, every changed spectator term commutes with the
    # measurement. A detuning difference d has norm |d|/54. Two unitary
    # differences bound the change of a probability by |d|/27.
    pairs = []
    for j in (0, 1):
        distance = abs(earlier[j + 2, 1] - earlier[j, 1]) + 2 * s.EPS
        bound = distance / 27
        if np.max(abs(q[j + 2] - q[j]) - 2 * radii) > bound:
            raise ValueError("Field transfer")
        pairs.append({"from": j, "to": j + 2, "probability_change_bound": float(bound)})
    # Include the pair for which the shared-contact shift stays exactly zero.
    differences = np.r_[q[1::2, 1] - q[::2, 1], q[3, 1] - q[0, 1]]
    if not all(differences + 2 * radii[1] < 0):
        raise ValueError("Unresolved effect")
    return num, earlier, fit, q, radii, pairs


def make():
    data = json.loads(SOURCE.read_bytes())
    ref = json.loads(s.INPUT.read_bytes())
    assert data["chart_sha256"] == digest(beam.CHART)
    assert data["star_sha256"] == ref["star_sha256"]
    assert data["manifest_sha256"] == ref["manifest_sha256"]
    assert data["field_trials"] == s.SHOTS and data["band"] == s.BAND
    n = data["terminal_trials"]
    assert n == s.sr.cm.N
    num, early, fit, q, cost, pairs = analyse(data, ref)
    # Forecast all positions from the earlier unpiloted records through
    # stop three and the new first differences at stop four.
    m = one.read(ref["panels"], ref["unlabelled"], ref["mark_then_return"])[2]
    y = np.array(m[:3], float).sum(axis=0)
    occup = np.stack([np.broadcast_to(y, q.shape), y + q], axis=1)
    answers = np.concatenate([1 - occup.sum(axis=2, keepdims=True), occup], axis=2)
    error = np.outer([3, 4], np.r_[cost.sum(), cost]) + s.BIN

    # Open the reserved locations only after both groups are fixed.
    raw = {tuple(w["word"]): w for w in data["reserve"]}
    assert all(x["locations"] == ref["reserve"][0]["outcomes"] for x in raw.values())
    counts = np.stack([raw[key]["counts"] for key in KEYS]) / n
    assert (counts.sum(axis=2) == 1).all()
    if np.any(abs(answers - counts) > error):
        raise ValueError("Location forecast")
    for row in pairs:
        a, b = row["from"], row["to"]
        mx = float(np.max(abs(counts[a, 1] - counts[b, 1])))
        row["largest_observed"] = mx
        if mx > row["probability_change_bound"] + 2 * s.BIN:
            raise ValueError("Location match")
    effects = np.r_[
        counts[1::2, 1, 2] - counts[::2, 1, 2], counts[3, 1, 2] - counts[0, 1, 2]
    ]
    assert all(effects < -2 * s.BIN)
    return {
        "manifest_sha256": data["manifest_sha256"],
        "signs_sha256": digest(SOURCE),
        "calibration_sha256": digest(s.INPUT),
        "words": [list(k) for k in KEYS],
        "numerators": num.tolist(),
        "earlier": early.tolist(),
        "max_error_third": float(fit),
        "fourth_transfers": q.tolist(),
        "radii": cost.tolist(),
        "pairs": pairs,
        "third_occupied": counts[:, 0, 2].tolist(),
        "fourth_occupied": counts[:, 1, 2].tolist(),
        "contrasts": [[0, 1], [2, 3], [0, 3]],
        "matched_common_field_prediction": [
            float(q[3, 1] - q[0, 1] + sign * 2 * cost[1]) for sign in (-1, 1)
        ],
        "effects": [[d - 2 * s.BIN, d + 2 * s.BIN] for d in effects],
        "held_forecasts": int(counts.size),
        "largest_location_error": float(np.max(abs(answers - counts))),
        "max_location_allowance": float(error.max()),
    }


if __name__ == "__main__":
    print(json.dumps(make(), indent=1, allow_nan=False))
