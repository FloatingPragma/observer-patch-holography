"""Bracketing station closes for the positive 0→1019 passage delivered to 1279.

Run with one argument, the root of Shuttle L3 archive 1020040. The digest is
for little-endian signed 16-bit [close, departure/arrival, station] labels.
"""

from hashlib import sha256
import json
from pathlib import Path
import sys

import numpy as np

from . import audit_carriers, audit_timing, surveys

HERE = Path(__file__).parent
KEY = "1020040"
START, STOP, END = 561, 750, 900
STATIONS = audit_timing.HOMES


def passage(info, tape):
    """Cross-check the passage against the independently traced endpoint words."""
    trail = json.loads((HERE / "trail.json").read_bytes())
    (path,) = [
        row
        for row in trail["histories"][KEY]
        if row["homes"][0] == 0
        and row["homes"][-1] == 1019
        and len(row["homes"]) == STOP - START + 1
    ]
    _, _, _, paths = audit_carriers.lineage(info, tape, END)
    expected = (STATIONS.index(0), START, STATIONS.index(1019), STOP, 1)
    (digest,) = [row[-1] for row in paths if row[:-1] == expected]
    homes = np.asarray(path["homes"], dtype="<i2")
    assert sha256(homes.tobytes()).hexdigest() == digest == path["digest"]
    return homes


def sweep(homes, neighbours, appointments, direction):
    """Minimise future labels backwards or negated past labels forwards."""
    # reverse() takes the last slot first. Reverse each local schedule for
    # the forward pass. A ring branch bypasses all contacts in that write.
    assert direction in (-1, 1)
    labels = range(1, END + 1) if direction == 1 else range(END, 0, -1)
    records = np.full(
        (len(neighbours), len(STATIONS)), 0 if direction == 1 else END + 1, dtype="<i2"
    )
    chart = np.empty((END, len(STATIONS), len(STATIONS)), dtype="<i2")
    crossing = np.empty((len(homes), len(STATIONS)), dtype="<i2")
    for n in labels:
        # Between n-1 and n, the appointments are in array slot n-1.
        if n != labels.start:
            slot = n - 1 if direction == 1 else n
            local = appointments[slot, :, ::-direction]
            audit_timing.reverse(records, local.tolist(), neighbours)
        records[STATIONS, np.arange(len(STATIONS))] = -direction * n
        chart[n - 1] = -direction * records[list(STATIONS)]
        if START <= n <= STOP:
            crossing[n - START] = -direction * records[homes[n - START]]
    # Every step of the same lineage supplies a contact path.
    assert (np.diff(crossing, axis=0) >= 0).all()
    return chart, crossing


def measure(root):
    reference = json.loads((HERE / "waiting.json").read_bytes())
    assert tuple(reference["homes"]) == STATIONS
    saved = reference["histories"][KEY]
    info, tape, digest = surveys.open_survey(Path(root), 1279)
    assert info["passes"] >= END and digest == saved["manifest"]
    homes = passage(info, tape)
    neighbours = audit_timing.near(info["faces"])
    past, depart = sweep(homes, neighbours, tape["lab"], 1)
    future, arrive = sweep(homes, neighbours, tape["lab"], -1)
    # Check both directions on all five fixed stations against the same
    # 900-close table. A past bound is its corresponding inverse count.
    assert sha256(future.tobytes()).hexdigest() == saved["table"]
    labels = np.arange(1, END + 1)
    for i in range(len(STATIONS)):
        for j in range(len(STATIONS)):
            inverse = np.searchsorted(future[:, i, j], labels, side="right")
            assert np.array_equal(inverse, past[:, j, i])
    own = np.arange(START, STOP + 1)[:, None]
    local = homes[:, None] == np.asarray(STATIONS)
    assert np.array_equal(depart == own, local)
    assert np.array_equal(arrive == own, local)
    assert (depart > 0).all() and (depart <= own).all()
    assert (arrive <= END).all() and (arrive >= own).all()
    return np.stack((depart, arrive), axis=1).astype("<i2", copy=False)


if __name__ == "__main__":
    (root,) = sys.argv[1:]
    print(sha256(measure(root).tobytes()).hexdigest())
