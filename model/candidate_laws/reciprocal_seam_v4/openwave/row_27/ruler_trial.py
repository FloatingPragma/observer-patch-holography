"""Match all three field slots at crossing 23, then test colour reversal."""

import json
from math import pi, sqrt
from pathlib import Path

import networkx as nx
import numpy as np

from ... import charts
from . import colour_registration as cr
from . import guide_scale as field

OUT = Path(__file__).with_suffix(".json")
PAIR = (2, 3)


def registrations(raw, panel):
    """Use only listener signs to pair the slots, then unblind their ports."""
    homes = panel["owners"]
    taps = {(a, b): np.array(row).reshape(3, 3) for a, b, *row in panel["taps"]}
    _, frames, _ = field.recover(homes, taps)
    rows = {r[1]: r for r in raw}
    left, right = (
        dict(zip(frames[i], rows[homes[i]][3:6], strict=True)) for i in (1, 2)
    )
    if 3 in right.values():
        left, right = right, left
    return sorted(
        ((left[j], right[j]) for j in range(3)), key=lambda p: (3, 1, 10).index(p[0])
    )


def exterior(raw, sheet):
    """Course of the fixed compensating flux, avoiding every neutral site."""
    homes, edges = sheet
    by_id = {r[0]: r[1] for r in raw}
    g = nx.Graph(
        (r[1], by_id[r[6 + k]])
        for r in raw
        for k in range(3)
        if r[12 + k] != -128 and r[6 + k] in by_id
    )
    g.remove_nodes_from(homes)
    x, y = (edges[i, 0][0] for i in PAIR)
    dist = nx.single_source_shortest_path_length(g, y)
    path = [x]
    while x != y:
        x = min(k for k in g[x] if dist[k] == dist[x] - 1)
        path.append(x)
    assert len(path) >= 4
    return path


def zero_field(sheet):
    homes, edges = sheet
    return homes, {
        key: [peer, order, 0, port] for key, (peer, order, _, port) in edges.items()
    }


def report():
    data = json.loads(field.OUT.read_bytes())
    rays = charts.booked_generators()[:, :3, :3]
    panels = []
    for name, sheet in cr.guide.registration().items():
        raw = data["rows"][name]
        aligned = registrations(raw, data["entries"][name])
        x = [a for a, b in aligned]
        y = [charts._opposites()[b] for a, b in aligned]
        t, arrival, _, m = cr.meeting(zero_field(sheet), PAIR)

        def odd(a, c):
            return m * (1 - cr.overlap(a, rays[c])) / 2

        def phase(cols):
            a, b, c = cols
            out = []
            for sign in (-1, 1):
                u = charts.pulse(b, sign * pi / 2)[:3, :3]
                out.append(odd(u @ rays[a] @ u.conj().T, c))
            return out

        panels.append(
            dict(
                entry=name,
                holders=sheet[0][1:3],
                parked_path=exterior(raw, sheet),
                stop=t,
                arrival=arrival,
                ports=aligned,
                joint_odd=[odd(rays[a], b) for a, b in zip(x, y, strict=True)],
                meet=m,
                phase_x=phase(x),
                phase_y=phase(y),
            )
        )
    u = (1 - 2 / sqrt(5)) / 3
    return dict(
        manifest=data["manifest"],
        priority=cr.guide.PIN,
        proper_floor=u - u * u / 2,
        panels=panels,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
