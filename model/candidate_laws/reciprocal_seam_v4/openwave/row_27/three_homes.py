"""A rank-two surface panel on the paired registration and a closed timing comparison."""

from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product
import json
from pathlib import Path

import numpy as np

from . import mark_fields as field
from ..row_26 import (
    screen_area,
    screen_counts,
    screen_curvature as curv,
    screen_inputs,
    screen_patch,
)

OUT = Path(__file__).with_suffix(".json")
# A B C mirrors, D E F homes. All same-type, each keeps one fixed aperture.
SIX = (1597158435, 1597158443, 1597158446, 1597158639, 1597158626, 1597158629)
TOURS = ((3, 0), (3, 1), (4, 2), (4, 0), (5, 1), (5, 2))


def select(data, ports, areas):
    ranks = field.ranks(ports, areas)
    usable = {
        i
        for i, r in ranks.items()
        if r == 2 and all(areas[k] > 0 for p in ports[i] for k in p)
    }
    xy, _ = screen_area.lattice(data)
    index = {
        tuple(x): i
        for i, x, pair in zip(data["ids"], xy, data["pairs"], strict=True)
        if usable.issuperset(pair)
    }
    names = {tuple(row): n for n, *row in data["routes"]}
    home = np.array(list(index))
    # Search eight signed right tetrahedra at each usable origin,
    # with W one of the eight box corners. Require all twelve controls.
    panels = []
    scalar = 0

    def add(x):
        return np.fromiter((tuple(y) in index for y in x), dtype=bool)

    for sign in product((1, -1), repeat=3):
        axes = np.diag(2 * np.array(sign))
        triangle = [axes[i] + axes[j] for i, j in [(0, 1), (0, 2), (1, 2)]]
        ok = np.ones(len(home), bool)
        for v in [*axes, *triangle, *[-z // 2 for z in triangle]]:
            ok &= add(home + v)
        scalar += int(ok.sum())
        for origin in home[ok]:
            for w in product((-2, 2), repeat=3):
                base = np.vstack([np.zeros(3, dtype=int), axes, w])
                corners = np.array([base[i] + base[j] for i, j in curv.PAIRS])
                layout = np.vstack([base, corners, -corners // 2])
                ids = [index.get(tuple(z + origin)) for z in layout]
                if None not in ids and len(set(ids)) == len(ids):
                    panels.append(ids)
    refs = min(panels)
    rows = np.searchsorted(data["ids"], refs)
    stations = screen_counts.terminal_counts(data)[rows]
    pair = np.array([[names[tuple(v)] for v in row] for row in stations])
    coords = xy[rows] - xy[rows[:1]]
    return (
        dict(
            eligible_marks=len(usable),
            eligible_pairs=len(home),
            scalar=scalar,
            panels=len(panels),
        ),
        refs,
        pair,
        coords,
    )


def links():
    cases = set()
    for k, (i, j) in enumerate(curv.PAIRS):
        cases.update([(i, 0), (j, 0), (j, i)])
        for b in (5 + k, 11 + k):
            cases.update((b, m) for m in (0, i, j))
    return sorted(cases)


def gram(ports):
    ids, _, h = screen_patch.read()
    g = defaultdict(Counter)
    for n in ids[h == 0]:
        for p in ports.get(n, []):
            if p:
                for i, v in p.items():
                    for j, u in p.items():
                        g[i][j] += v * u
    return g


def launch(source, targets, ports, areas, g):
    """Exact first nonzero time in the nine signed slot transfers."""
    need = set(targets)
    active = ports[source]
    assert all(active)
    rows = {}
    for t in range(1, 6):
        new = []
        for path in active:
            assert all(areas[k] > 0 for k, v in path.items() if v)
            new.append({k: Q(v, 3 * areas[k]) for k, v in path.items() if v})
        for y in sorted(need):
            block = [
                [
                    sum((u.get(k, Q(0)) * v for k, v in r.items()), Q(0))
                    for r in ports[y]
                ]
                for u in new
            ]
            top = max(abs(v) for row in block for v in row)
            if top:
                rows[y] = (t, top, block)
        need -= rows.keys()
        if not need:
            return rows
        active = []
        for u in new:
            p = defaultdict(Q)
            for i, v in u.items():
                for j, w in g[i].items():
                    p[j] -= w * v / 3
            active.append(p)
    raise ValueError("Unresolved transfer")


def survey(pair, ports, areas):
    g = gram(ports)
    requests = defaultdict(set)
    for i, j in links():
        for x, y in zip(pair[j].tolist(), pair[i].tolist(), strict=True):
            if x != y:
                requests[x].add(y)
                requests[y].add(x)
    found = {x: launch(x, targets, ports, areas, g) for x, targets in requests.items()}
    for x, targets in found.items():
        for y, (t, r, values) in targets.items():
            assert found[y][x] == (
                t,
                r,
                [list(row) for row in zip(*values, strict=True)],
            )
    return found


def closure(times):
    # One slot per mirror and one per sender, each used twice. We also
    # verify fixed mirror slot 1 in place of 0 with no timing change.
    readings = []
    for slot in [0, 1]:
        panel = []
        for i, j in TOURS:
            x, y = SIX[i], SIX[j]
            t, _, block = times[x][y]
            k = block[2][slot]
            assert k
            panel.append(
                dict(
                    home=x,
                    mirror=y,
                    slot=slot,
                    write=2 * t,
                    tap=str(k),
                    return_strength=str(k * k),
                )
            )
        readings.append(panel)
    return readings


def report():
    d = screen_inputs.read()
    ports, areas = field.chart()
    selection, ids, pair, x = select(d, ports, areas)
    times = survey(pair, ports, areas)
    lookup = {name: np.array(route) for name, *route in d["routes"]}
    vectors = np.array([lookup[SIX[j]] - lookup[SIX[i]] for i, j in TOURS])
    assert sorted(map(tuple, vectors[::2])) == sorted(map(tuple, vectors[1::2]))
    base = x[1:5]
    wedge = np.array([np.cross(base[i - 1], base[j - 1]) for i, j in curv.PAIRS]) // 4
    q = np.column_stack([wedge * wedge, 2 * wedge * np.roll(wedge, 1, axis=1)])
    lengths = ((x[:, None] - x[:5]) ** 2 @ screen_area.AXES) / 4
    assert not curv.contrasts(lengths).any()
    two = np.zeros((len(pair), 5), int)
    legs = []
    for i, j in links():
        delay = [
            times[u][v][0] if u != v else 0
            for u, v in zip(pair[j], pair[i], strict=True)
        ]
        two[i, j] = sum(t * t for t in delay)
        if i < 5:
            two[j, i] = two[i, j]
        legs.append([i, j, *delay])
    return dict(
        manifest=d["manifest_sha256"],
        registration=screen_patch.PIN,
        extract=screen_inputs.EXTRACT,
        selection=selection,
        reports=ids,
        receivers=pair.tolist(),
        marks=len(times),
        directions=abs(round(np.linalg.det(q))),
        legs=legs,
        unique_nontrivial_legs=sum(map(len, times.values())) // 2,
        least_peak=str(min(y[1] for rows in times.values() for y in rows.values())),
        unit_speed_square=two[:5].tolist(),
        unit_speed_closures=curv.contrasts(two).tolist(),
        displacements=vectors.tolist(),
        returns=closure(times),
        scope="Free field follow-up on registered contacts. Fixed impulse clocks with prompt reflection. The travel-time comparison is a calibration control.",
    )


if __name__ == "__main__":
    OUT.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n")
