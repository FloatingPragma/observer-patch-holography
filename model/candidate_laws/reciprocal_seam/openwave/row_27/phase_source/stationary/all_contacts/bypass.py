"""A four-face path whose direct lobe has already passed before the source return."""

import argparse
import json
import networkx as nx
import numpy as np

from ....pentagon_light.atlas import charts, neighbours, rim
from ..measure import launch, Detector, Survey, forecast, require, evolve, SPAN, SCALE
from .measure import HERE, matches, clean


def detector(y):
    pos = np.argmax((y[:-1] > 0) & (y[1:] < 0), axis=0)
    columns = np.arange(7)
    a, b = y[pos, columns], y[pos + 1, columns]
    require(min(a) > 0 > max(b) and max(pos + 1) <= 14, "Outside direct lobe")
    t = pos + a / (a - b)
    arrow = np.exp(1j * np.arange(6) * np.pi / 3) @ t[1:]
    require(abs(arrow) > 1, "Indeterminate direction")
    return dict(zero=t[0], angle=np.angle(arrow, deg=True), last=int(max(pos + 1)))


def run():
    data = json.loads((HERE.parent / "readings.json").read_text())
    D = (data["odd"][0] - data["odd"][1]) / SCALE
    s = Survey(4)
    det = Detector(s)
    ring = charts(s)[0]
    p, q = ring[8][2], ring[8][6]
    require((p, q) == (34, 18) and nx.shortest_path_length(s.dual, p, q) == 4, "Chord")
    # Two interior cells just inside the middle of the chord.
    plate = sorted(set(s.dual[21]).intersection(ring[7]))
    sites = [[f, *neighbours(s, f)] for f in (p, q)]
    ports = np.array([[det.faces[f] for f in row] for row in sites])
    k = np.zeros(det.ch.S)
    k[det.idx[512, 768]] = 4
    drive = [launch(det, f)[1] for f in (p, q)]
    obs = evolve(det, ports, np.column_stack([k, *drive]))
    pilot = obs[:, :, :, 0]
    starts = np.argmax(abs(pilot) > 1e-15, axis=0)
    # Influence can traverse at most one dual link per comparison.
    support = [f for f, _ in s.full.sides[s.full.index[512, 768]]]
    distance = nx.multi_source_dijkstra_path_length(s.dual, support, weight=None)
    require(
        np.array_equal(starts, [[distance[f] + 1 for f in row] for row in sites]),
        "Pilot support",
    )
    # Diagnostic change of local wave weight with no source. This is
    # an instrument control and is never fed to the gravity prediction.
    area = det.ch.area("corners").copy()
    area[[det.faces[f] for f in plate]] *= 1.05
    e = np.column_stack(drive)
    b = np.zeros((det.ch.F, 2))
    changed = [b[ports]]
    for t in range(SPAN):
        b -= (det.ch.C.T @ e) / (3 * area[:, None])
        e += det.ch.C @ b / 3
        changed.append(b[ports])
    runs = []
    for i in (0, 1):
        j = 1 - i
        blank = obs[:, j, :, i + 1]
        x = forecast(D, pilot, i, j, 1, 0)
        direct = detector(blank)
        control = detector(np.array(changed)[:, j, :, i])
        onset = int(starts[i, 0] + starts[j].min())
        require(
            onset == 17 and np.all(x[:onset] == 0) and max(abs(x[onset])) > 0,
            "Return support",
        )
        require(max(abs(x[17:]).ravel()) > 1e-6, "No late response")
        require(
            abs(direct["angle"] - control["angle"]) > 0.001
            and abs(direct["zero"] - control["zero"]) > 1e-5,
            "No sensitivity",
        )
        runs.append(
            dict(
                sender=sites[i][0],
                receiver=sites[j][0],
                receiver_owners=[a for a, _ in rim(s, sites[j][0])],
                first_possible=onset,
                peak_after=float(abs(x[17:]).max()),
                direct=direct,
                control=control,
            )
        )
    return clean(
        dict(plate=plate, apertures=sites, first_pilot=starts.tolist(), runs=runs)
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--verify", action="store_true")
    x = run()
    if p.parse_args().verify:
        require(matches(HERE / "bypass.json", x), "Changed path")
        print("Verified direct pulse, causal support and area test.")
    else:
        print(json.dumps(x, indent=2))
