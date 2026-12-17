"""Exact shell gaps and two independent geometric variations invisible at all fitted homes."""

import json
from fractions import Fraction as F
from math import log, pi
from pathlib import Path

from ...join import placement as pos

HERE = Path(__file__).resolve().parent


def proof():
    merged = json.loads((HERE.parents[1] / "join" / "proof.json").read_text())
    cuts = json.loads((HERE.parents[1] / "contraction" / "result.json").read_text())
    assert (
        list(pos.KEYS) == merged["order"]["keys"]
        and merged["manifest"] == cuts["manifest"]
    )

    def distances(centre):
        ref = pos.ROWS[pos.KEYS.index(1597150000 + centre)]
        return {
            k - 1597150000: F(pos.d2(ref, v), pos.UNIT**2)
            for k, v in zip(pos.KEYS, pos.ROWS, strict=True)
        }

    d = distances(1113)
    rows = []
    for label, r, width in (
        ("calibration", F(3, 4), F(1, 5)),
        ("enlarged", F(21, 20), F(1, 25)),
    ):
        chosen = cuts["settings"][label]["inside"]
        assert sorted(k for k in d if d[k] < (r - width) ** 2) == chosen
        assert all(v < (r - width) ** 2 or v > (r + width) ** 2 for v in d.values())
        b, c = r - width * F(4, 5), r - width * F(2, 5)
        eps = width / 10
        assert 0 < r - width < b - eps < b + eps < c - eps < c + eps < r - eps
        det = c * c - b * b
        assert det > 0
        rows.append(
            {
                "label": label,
                "homes": chosen,
                "radius": str(r),
                "half_gap": str(width),
                "centres": [str(b), str(c)],
                "half_width": str(eps),
                "jacobian_factor": str(det),
                "required_rate_slope_times_eta": -log(4 / 3) / (8 * pi * float(r) ** 2),
            }
        )
    dc = distances(1118)
    wanted = cuts["settings"]["observer_0"]["inside"]
    assert 1117 in wanted and 796 not in wanted and dc[1117] > dc[796]
    return {
        "manifest": merged["manifest"],
        "centre": 1113,
        "fitted_homes": len(d),
        "matched": rows,
        "consistent_slope_ratio": str((F(21, 20) / F(3, 4)) ** 2),
        "nonball_at_C": {"farther_inside": 1117, "nearer_outside": 796},
    }


if __name__ == "__main__":
    print(json.dumps(proof(), indent=2))
