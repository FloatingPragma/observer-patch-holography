"""Two-mirror returns on the same clock as the two single-mirror echoes."""

from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from . import centre_beacons as b

OUT = Path(__file__).with_suffix(".json")
PAIRS = [(115, 47), (45, 40), (47, 7), (115, 40)]
SCALE = 10**12


def returns(lap, area, a, z):
    """Columns both, a only, z only, neither. Each has + and − copies."""
    q = np.zeros((len(area), 8))
    q[b.CENTRE] = [0.1, -0.1] * 4
    p = np.zeros_like(q)
    readings = []
    for _ in range(7):
        p -= lap @ q / 3
        q += p / (3 * area[:, None])
        q[a, :4] += p[a, :4]
        q[z, [0, 1, 4, 5]] += p[z, [0, 1, 4, 5]]
        both, left, right, blank = (p[b.CENTRE, ::2] - p[b.CENTRE, 1::2]) / 0.2
        readings.append([left - blank, right - blank, both - left - right + blank])
    return np.array(readings).T


def read():
    raw = b.OUT.read_bytes()
    old = json.loads(raw)
    src, g, *_ = b.cap_mix.chart_data()
    assert old["source"] == src and old["centre"] == [346, b.CENTRE]
    sites = {r["face"]: r for r in old["beacons"]}
    contacts = {tuple(r["ports"]): r for r in old["pairs"]}
    c = csr_matrix(g["curl"])
    lap = (c.T @ c).tocsr()
    loops = []
    for a, z in PAIRS:
        x, y = sites[a], sites[z]
        left, right, joint = returns(lap, g["area"], a, z)
        for record, arm in [(x, left), (y, right)]:
            assert abs(arm[:3]).max() < 1e-12
            assert abs(arm[3] - float(F(record["central_contrast"]) ** 2)) < 1e-12
        n = np.flatnonzero(abs(joint) > b.THRESHOLD)[0] + 1
        rim = contacts[a, z]
        assert 2 * (n - 4) == rim["both_counts"]
        expected_square = 4 * F(rim["unit_contrast"])
        for station in (x, y):
            expected_square *= F(station["central_contrast"]) ** 2
        assert abs(joint[: n - 1]).max() < 1e-12
        assert abs(joint[n - 1] - float(expected_square) ** 0.5) < 1e-12
        loops.append(
            dict(
                faces=[a, z],
                owners=[x["owner"], y["owner"]],
                detector_degrees=abs(x["degrees"] - y["degrees"]),
                spoke_counts=[4, 4],
                loop_count=int(n),
                mixed_through_first=np.rint(joint[:n] * SCALE).astype(int).tolist(),
            )
        )
    return dict(
        source=src,
        centre=old["centre"],
        centre_beacons_sha256=sha256(raw).hexdigest(),
        scale=SCALE,
        loops=loops,
    )


if __name__ == "__main__":
    print(json.dumps(read(), indent=2))
