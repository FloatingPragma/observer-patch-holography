"""Link the five-beacon aperture to two of its neighbours by measured round trips."""

from itertools import permutations
import json
from math import sqrt
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix

from . import centre_beacons as b

OUT = Path(__file__).with_suffix(".json")
# In cyclic order. Each owner is incident on the indicated face.
STATIONS = {47: 104, 39: 368, 41: 344, 7: 87}
REFERENCE = 47
INTERVAL = 128
THRESHOLD = 1.0e-5


def pulse_intervals(lap, area, i):
    """Independent fair tags with the first field still present. No mirror."""
    signs = np.array([[-1, -1, 1, 1], [-1, 1, -1, 1]])
    q = np.zeros((len(area), 4))
    p = q.copy()
    out = []
    for n in range(INTERVAL + 2):
        if n in (0, INTERVAL):
            q[i] += 0.1 * signs[n // INTERVAL]
        p -= lap @ q / 3
        q += p / (3 * area[:, None])
        if n % INTERVAL < 2:
            out.append(float(p[REFERENCE] @ signs[n // INTERVAL] / 0.4))
    stops = []
    for a, beta in (out[:2], out[2:]):
        assert abs(a) > THRESHOLD + 2e-6 or abs(a) < 1e-12
        stops.append(1 if abs(a) > THRESHOLD else 2)
        if stops[-1] == 2:
            assert abs(beta) > THRESHOLD + 2e-6
    return dict(
        sender=i,
        two_signed_samples_per_tag=out,
        receiver_counts=[stops[0], INTERVAL + stops[1]],
    )


def run():
    source, g, *_ = b.cap_mix.chart_data()
    chart, _, _, chart_source = b.fc.echo.sphere_input.build(False)
    assert source == chart_source == json.loads(b.OUT.read_text())["source"]
    for face, owner in STATIONS.items():
        assert any(owner in chart.seams[k] for k in chart.curl[face])
    curl = csr_matrix(g["curl"])
    lap = (curl.T @ curl).tocsr()
    tags = [pulse_intervals(lap, g["area"], i) for i in STATIONS if i != REFERENCE]
    assert all(
        t["receiver_counts"][1] - t["receiver_counts"][0] == INTERVAL for t in tags
    )
    readings = []
    for i, j in permutations(STATIONS, 2):
        n, signal = b.radar(lap, g["area"], i, j)
        readings.append(
            dict(sender=i, mirror=j, first_bin=n, signed_contrast=float(signal))
        )
    ratio = (INTERVAL + 1) / (INTERVAL - 1)
    return dict(
        source=source,
        stations=[[k, v] for k, v in STATIONS.items()],
        marks=dict(receiver=REFERENCE, emission_spacing=INTERVAL, readings=tags),
        round_trips=readings,
        conditional_direct_test=dict(
            lower_diagonal=3 / ratio,
            upper_side=2 * ratio,
            symmetric_delay_error_limit=(3 / ratio - 2 * sqrt(2) * ratio)
            / (1 + sqrt(2)),
        ),
        proper_flight_time=None,
        curvature=None,
    )


if __name__ == "__main__":
    print(json.dumps(run(), indent=2, allow_nan=False))
