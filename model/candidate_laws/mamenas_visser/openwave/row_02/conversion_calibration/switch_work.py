"""Compare optically calibrated store and switching meters on the four archived donors."""
import json
from math import asin, atan2, cos, log, pi, sin, sqrt
from pathlib import Path

import numpy as np

from .work_store import OSC, SHOTS, STORAGE_RATE, extract, pulse

HERE = Path(__file__).resolve().parent
GAPS = {"photon": OSC, "store_01": STORAGE_RATE, "store_12": STORAGE_RATE,
        "switch_01": STORAGE_RATE}


def top_up(state):
    """Reversible resonant exchange between store 1/switch 1 and store 2/switch 0."""
    out = state.copy()
    out[..., 1, 1], out[..., 2, 0] = state[..., 2, 0], state[..., 1, 1]
    return out


def run(occupied, blank, start, switch, steps, topup, angle, rng):
    # Sector, orbital, optical number, store and switching meter.
    initial = np.zeros((2, 3, 2, 3, 2), complex)
    initial[1, :, 0, start, switch] = occupied
    ready = top_up(initial) if topup else initial.copy()
    for level in range(2):
        ready[..., level] = pulse(ready[..., level], occupied, blank, 0, steps, angle)
    # Uncompute the top-up on rejected trials. Converted trials have store level 0.
    final = top_up(ready) if topup else ready
    probs = (abs(final)**2).sum(axis=1)
    np.testing.assert_allclose(probs.sum(), 1, rtol=0, atol=1e-13)
    draws = rng.multinomial(SHOTS, probs.ravel()).reshape(probs.shape)
    return [{"sector": int(s), "photons": int(p), "store": int(w), "switch": int(c),
             "count": int(draws[s, p, w, c])} for s, p, w, c in zip(*draws.nonzero())]


def calibrate(frequency, rng):
    counts = [int(rng.binomial(SHOTS, (1 + q)/2)) for q in (cos(frequency), sin(frequency))]
    x, y = (2*n/SHOTS - 1 for n in counts)
    # Simultaneous signed-mean bounds on 2 coordinates × 4 meters × 2 stations.
    radius = sqrt(2*log(2*16/0.01)/SHOTS)
    error = asin(sqrt(2)*radius/np.hypot(x, y))
    center = atan2(y, x)
    return {"positive_x_y": counts, "interval": [center-error, center+error]}


def acquire():
    digest, contrast, stocks = extract()
    stations = []
    for seed in (284021, 284023):
        rng = np.random.default_rng(seed)
        calibration = {key: calibrate(f, rng) for key, f in GAPS.items()}
        panels = []
        for port, (neighbor, _, _, _, occupied, blank) in stocks.items():
            for name, start, switch, steps, topup, angle in (
                ("switch_one_store_one", 1, 1, 2, True, pi/4),
                ("switch_idle_store_two", 2, 0, 2, False, pi/4),
                ("empty_switch", 1, 0, 2, True, pi/4),
                ("converter_off", 1, 1, 2, True, 0),
                ("changed_converter_one", 1, 0, 1, False, pi/4),
            ):
                rows = run(occupied, blank, start, switch, steps, topup, angle, rng)
                panels.append({"port": port, "neighbor": neighbor, "mode": name,
                               "store_before": start, "switch_before": switch, "rows": rows})
        stations.append({"seed": seed, "calibration": calibration, "panels": panels})
    return {"source_sha256": digest, "contrast": contrast, "starts_per_panel": SHOTS,
            "stations": stations}


def residual(panel, cal):
    hits = [r for r in panel["rows"] if r["photons"]]
    if not hits:
        return None
    row, = hits
    keys = ["store_01", "store_12"][row["store"]:panel["store_before"]]
    if panel["switch_before"] > row["switch"]:
        keys.append("switch_01")
    lo, hi = cal["photon"]["interval"]
    return [lo - sum(cal[key]["interval"][1] for key in keys),
            hi - sum(cal[key]["interval"][0] for key in keys)]


if __name__ == "__main__":
    receipt = acquire()
    (HERE/"switch_counts.json").write_text(json.dumps(receipt, indent=2) + "\n")
    for station in receipt["stations"]:
        for panel in station["panels"]:
            if panel["port"] == 1:
                print(station["seed"], panel["mode"], residual(panel, station["calibration"]),
                      sum(r["count"] for r in panel["rows"] if r["photons"]))
