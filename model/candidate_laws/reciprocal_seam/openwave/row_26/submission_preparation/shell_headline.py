"""Check the OW-26 static shell comparison offline, optionally against the public camera."""

import argparse
from collections import deque
from fractions import Fraction as Q
from hashlib import sha256
import json
from pathlib import Path

HERE = Path(__file__).resolve().parent
CENTRE = 1597173357
CAMERA_SHA256 = "b2d6d94ff0977a06fd3d8d98edcb7b556595cbf7df7ab94b8fb0419928173de4"


def panel(centre, neighbours):
    """Only contacts incident to a station strictly inside the outer terminal matter."""
    distance = {centre: 0}
    queue = deque([centre])
    edges = set()
    while queue:
        i = queue.popleft()
        if distance[i] == 4:
            continue
        for j in neighbours(i):
            edges.add(tuple(sorted((i, j))))
            if j not in distance:
                distance[j] = distance[i] + 1
                queue.append(j)
    return distance, sorted(edges)


def read_camera(path):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != CAMERA_SHA256:
        raise ValueError("Different face camera")
    rows = {row[0]: row for row in json.loads(raw)["nodes"]}

    def neighbours(i):
        row = rows[i]
        for slot, (j, reverse, word, rank) in enumerate(zip(*row[4:8], strict=True)):
            if word >> 4 == 3:
                continue
            peer = rows[j]
            if (peer[4][reverse], peer[5][reverse], peer[7][reverse]) != (i, slot, rank) or rank == 0:
                raise ValueError("Enrolled endpoints disagree")
            yield j

    return panel(CENTRE, neighbours)[1]


def read_shell(edges, rings, a, b):
    """Eliminate free nodes of a unit-conductance network by exact star-mesh reduction."""
    graph = {}

    def add(i, j, g):
        if i == j:
            return
        for u, v in ((i, j), (j, i)):
            links = graph.setdefault(u, {})
            links[v] = links.get(v, 0) + g

    def terminal(i):
        return {a: "in", b: "out"}.get(rings[i], i)

    for i, j in edges:
        if a <= rings[i] <= b and a <= rings[j] <= b:
            add(terminal(i), terminal(j), Q(1))
    steps = []
    for i in sorted(u for u in graph if isinstance(u, int)):
        links = graph.pop(i)
        total = sum(links.values())
        steps.append((i, links, total))
        for j in links:
            del graph[j][i]
        ports = list(links)
        for n, j in enumerate(ports):
            for k in ports[n + 1:]:
                add(j, k, links[j] * links[k] / total)
    voltage = {"in": Q(1), "out": Q(0)}
    for i, links, total in reversed(steps):
        voltage[i] = sum(g * voltage[j] for j, g in links.items()) / total
    return 1 / graph["in"]["out"], voltage


def compare(edges, centre):
    neighbours = {}
    for i, j in edges:
        neighbours.setdefault(i, []).append(j)
        neighbours.setdefault(j, []).append(i)
    rings, _ = panel(centre, neighbours.__getitem__)
    first, _ = read_shell(edges, rings, 1, 2)
    second, _ = read_shell(edges, rings, 2, 4)
    whole, volts = read_shell(edges, rings, 1, 4)
    middle = {u: volts[u] for u in rings if rings[u] == 2}
    return second / first, whole - first - second, middle


def dust_clocks(path):
    """Compare the exact inverse-radius forecasts with the native timestamp bins of the dust fixture."""
    controls = json.loads(path.read_text())["positive_controls"]
    if [arm["arm"] for arm in controls] != ["ordinary", "held"]:
        raise ValueError("Missing clock preparations")
    for arm in controls:
        records = arm["calibration"] + [arm["held_radar_and_clock"]]
        bounds = []
        for record in records:
            t = record["emitted"]
            gap = record["received"][1] - record["received"][0]
            bounds.append((Q(gap - 2, t + 2)**2, Q(gap + 2, t - 2)**2))
        near, middle, far = bounds
        for radius, read in ((7, middle), (12, far)):
            scale = (Q(1, 2) - Q(1, radius)) / (Q(1, 2) - Q(1, 4))
            low, high = (1 + (y - 1) * scale for y in near)
            if high < read[0] or low > read[1]:
                raise ValueError(f"Dust clock forecast misses radius {radius}")
        print(f"Dust {arm['arm']} arm: radius-4 calibration predicts clock bins at 7 and 12 within timing bounds.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--camera", type=Path, help="pinned LDC player-electric/face.json")
    args = parser.parse_args()
    data = json.loads((HERE / "shell_panel.json").read_text())
    if data["centre"] != CENTRE or data["camera_sha256"] != CAMERA_SHA256:
        raise ValueError("Different shell aperture")
    edges = [tuple(e) for e in data["enrolled_edges"]]
    if args.camera and read_camera(args.camera) != edges:
        raise ValueError("Published shell edges differ from the extraction")

    # One inner unit segment, four parallel outer paths with two segments each.
    control = [(0, 1), (1, 2)] + [(u, v) for k in range(4) for u, v in ((2, 3+k), (3+k, 7+k))]
    if compare(control, 0) != (Q(1, 2), 0, {2: Q(1, 3)}):
        raise ValueError("Spherical scaling control failed")
    ratio, defect, middle = compare(edges, CENTRE)
    if ratio != Q(36, 29) or defect != Q(20215, 2041658) or len(set(middle.values())) == 1:
        raise ValueError("Different shell readings")
    print(f"Outer / inner response {ratio}. Joined minus separate {defect}.")
    for i, v in sorted(middle.items()):
        print(f"Two-hop observer {i} reads {v} on the passive unit-voltage network.")
    dust_clocks(HERE.parent / "radial_clock_ruler" / "receipt.json")
