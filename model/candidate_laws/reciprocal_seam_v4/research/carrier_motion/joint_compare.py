"""Compare delivery predictions with separate colour interferometry."""

import json
from math import dist

from . import joint_frame as jf
from . import wave_map as wm
from .joint_plan import NAMES, PRIOR
from .registration import HERE, digest

RAW = HERE / "joint_distances.json"


def make():
    planned, counts, cal, lab = [
        json.loads(p.read_bytes()) for p in (jf.OUT, RAW, PRIOR, NAMES)
    ]
    assert digest(jf.OUT) == counts["prediction"] and counts["trials"] == wm.N
    assert all(
        s["manifest_sha256"] == counts["manifest_sha256"] for s in (planned, cal, lab)
    )
    reports = {}
    for t, home in zip("AB", "PW", strict=True):
        names = lab["opened"][t]["names"]
        table_key = str.maketrans(names, wm.LOCAL)
        pred = planned["homes"][home]
        table = cal["receivers"][t]
        report = {}
        for key in jf.PAIRS:
            n = wm.key(*key.translate(table_key))
            measured = wm.square(table["levels"], table["clocks"], counts["labs"][t][n])
            err = abs(measured - pred["predictions"][key])
            lo, hi = pred["bounds"][key]
            assert lo < measured - wm.D2 < measured + wm.D2 < hi
            wrong = pred["flip"][key]
            report[key] = {
                "measured": measured,
                "error": err,
                "wrong_gap": max(
                    0, wrong[0] - measured - wm.D2, measured - wm.D2 - wrong[1]
                ),
            }
        reports[home] = report
    p, w = planned["homes"].values()
    comparison = {}
    for i, a in p["centers"].items():
        x, y, z = w["centers"][i]
        comparison[i] = dist(a, [x, y, -z])
        for n, ((lo, hi), (left, right)) in enumerate(
            zip(p["coordinates"][i], w["coordinates"][i], strict=True)
        ):
            if n == 2:
                left, right = -right, -left
            assert max(lo, left) <= min(hi, right)
    return {
        "manifest_sha256": planned["manifest_sha256"],
        "forecast": digest(jf.OUT),
        "input": digest(RAW),
        "calibration": digest(PRIOR),
        "name_record": digest(NAMES),
        "measurements": reports,
        "position_errors": comparison,
        "survey_radius": wm.D2,
    }


if __name__ == "__main__":
    print(json.dumps(make(), separators=(",", ":")))
