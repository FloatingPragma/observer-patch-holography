"""A static conformal control on the seven-receiver threshold chart."""

from fractions import Fraction as Q
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

from ..row_28 import optical_patch as patch

OUT = Path(__file__).with_suffix(".json")
ALPHA, W = Q(1, 8), Q(1, 32)


def records():
    raw = patch.e.RECORD.read_bytes()
    assert sha256(raw).hexdigest() == patch.PIN
    d = json.loads(raw)
    raw = patch.e.archive.PANEL.read_bytes()
    assert sha256(raw).hexdigest() == d["panel_sha256"] == patch.e.PANEL_SHA
    panel = json.loads(raw)
    assert d["manifest_sha256"] == patch.e.MANIFEST
    assert d["receivers"] == panel["offsets"]
    points = d["control"]["supplied_coordinates_milli"][:7]
    return d, panel, points


def run():
    d, panel, points = records()
    D = panel["direct_records"]
    for i, j in combinations(range(7), 2):
        square = sum((a - b) ** 2 for a, b in zip(points[i], points[j], strict=True))
        assert (
            D[i][j] == D[j][i]
            and ((D[i][j] - 1) * 1000) ** 2 < square < (1000 * D[i][j]) ** 2
        )
    assert points[0] == [0, 0, 0]
    assert all(sum(i * i for i in p) > 500**2 for p in points[1:])
    radii = [j + 1 for j in D[0]]
    assert min(panel["productive_ticks"]) > 5001 + max(radii)

    # On the two half boxes F = (1 ± alpha*(x + |X|²))³.
    # Subtract at x and -x before averaging. Each transverse square averages w²/3.
    a, w = ALPHA, W
    odd = 3 * a * w + 2 * a**3 * w**3 / 4
    tilt = 12 * a * a * w**3 * (Q(1, 4) + Q(1, 3))
    # Integral x |X|^4 over the positive half divided by its volume.
    moment = w**5 * (Q(1, 6) + Q(1, 3) + Q(1, 5) + Q(1, 9))
    odd += 6 * a**3 * moment
    results = []
    for s in (1, -1):
        delta = s * odd + tilt
        results.append(
            dict(
                sign=s,
                acceleration_x=str(-s * a),
                scalar_curvature=str(-36 * s * a),
                G00=str(a * a - 12 * s * a),
                half_box_difference=str(delta),
            )
        )
    return dict(
        manifest_sha256=d["manifest_sha256"],
        panel_sha256=d["panel_sha256"],
        receivers=d["receivers"],
        optical_radii=radii,
        half_width=str(w),
        control="supplied static reconstruction of the receiver order only",
        profiles=results,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2))
