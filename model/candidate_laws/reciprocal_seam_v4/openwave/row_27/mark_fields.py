"""Level 202 first signed field taps at the paired-screen marks."""

from collections import Counter, deque
from fractions import Fraction as Q
import json
from pathlib import Path

import numpy as np

from ..row_26 import screen_counts, screen_inputs, screen_patch

OUT = Path(__file__).with_suffix(".json")


def chart():
    names, links, parity = screen_patch.read()
    edges = links.tolist()
    # Axes e0+e1+e2=0 in oblique lattice coordinates. Recover the component.
    root = int(np.searchsorted(names, screen_inputs.read()["observers"][1]))
    xy = {root: (0, 0)}
    queue = deque([root])
    while queue:
        i = queue.popleft()
        x, y = xy[i]
        sign = 1 - 2 * int(parity[i])
        for j, (u, v) in zip(edges[i], ((1, 0), (0, 1), (-1, -1)), strict=True):
            if j < 0:
                continue
            p = x + sign * u, y + sign * v
            if j not in xy:
                xy[j] = p
                queue.append(j)
            assert xy[j] == p
    assert len(xy) == len(set(xy.values())) == 16581
    # Walk each dart once, keeping the face to the right. A bridge is
    # traversed in both directions and contributes no net oriented area.
    side = {}
    areas = []
    for h in sorted(xy):
        for t, r in enumerate(edges[h]):
            if r < 0 or (h, t) in side:
                continue
            i, k = h, t
            a = 0
            while (i, k) not in side:
                j = edges[i][k]
                side[i, k] = len(areas)
                x, y = xy[i]
                xx, yy = xy[j]
                a += xx * y - yy * x
                i = j
                k = (k + 1) % 3
                while edges[i][k] < 0:
                    k = (k + 1) % 3
            assert (i, k) == (h, t) and not a % 6
            areas.append(a // 6)
    assert len(areas) == 2 + len(side) // 2 - len(xy)
    assert sum(a <= 0 for a in areas) == 1 and sum(areas) == 0
    ports = {}
    for i in xy:
        rows = []
        for k, j in enumerate(edges[i]):
            if j < 0:
                rows.append(None)
                continue
            a, b = side[i, k], side[j, k]
            rows.append({a: 1, b: -1} if a != b else {})
        ports[int(names[i])] = rows
    return ports, areas


def known(rows, areas):
    return {a for row in rows if row for a in row if areas[a] > 0}


def ranks(ports, areas):
    result = {}
    for name, *_ in screen_inputs.read()["routes"]:
        rows = ports[name]
        faces = {a for row in rows if row for a in row}
        inner = known(rows, areas)
        if inner != faces:
            assert len(inner) == 2 and all(rows)
        result[name] = max(0, len(faces) - 1)
    return result


def rank_table():
    return ranks(*chart())


def taps(ports, areas, x, y):
    """All one-write signed taps. A missing port does not count as a zero."""

    def one(u, v):
        if u is None or v is None:
            return None
        common = u.keys() & v.keys()
        assert all(areas[a] > 0 for a in common)
        return sum((Q(u[a] * v[a], 3 * areas[a]) for a in common), Q(0))

    return [[one(u, v) for v in ports[y]] for u in ports[x]]


def survey(ports, areas, marks, refs, rank):
    rows = []
    for ref in refs:
        record = {"reference": ref, "ends": list(marks[ref])}
        # All named launch and reception slots against each reference end.
        active = []
        for x in marks[ref]:
            selected = set()
            total = 0
            nonzero = 0
            for y in rank:
                panel = taps(ports, areas, x, y)
                vals = [v for row in panel for v in row if v is not None]
                total += len(vals)
                if any(vals):
                    selected.add(y)
                    nonzero += sum(v != 0 for v in vals)
            active.append(selected)
            record.setdefault("scan", []).append(
                dict(available=total, nonzero=nonzero, prompt_marks=len(selected))
            )
        record["both_legs_prompt"] = sum(
            x in active[0] and y in active[1] for x, y in marks.values()
        )
        rows.append(record)
    return rows


def first(ports, areas, gram, x, y, i, j):
    """Second write needed only for disjoint supports at both ends."""
    panel = taps(ports, areas, x, y)
    u, v = ports[x][i], ports[y][j]
    assert u and v and all(areas[a] > 0 for a in u.keys() | v.keys())
    k = panel[i][j]
    if not k:
        assert not any(value for row in panel for value in row)
        k = -sum(
            Q(u[a] * v[b] * gram[a, b], 27 * areas[a] * areas[b]) for a in u for b in v
        )
        assert k
        t = 2
    else:
        t = 1
    return dict(
        slots=[i, j], tap=str(k), home_write=2 * t, return_coefficient=str(k * k)
    )


def report():
    ports, areas = chart()
    degree = ranks(ports, areas)
    data = screen_inputs.read()
    labels = {tuple(r[1:]): r[0] for r in data["routes"]}
    routes = screen_counts.terminal_counts(data)
    layers = dict(zip(data["ids"], routes, strict=True))
    marks = {h: [labels[tuple(v)] for v in fields] for h, fields in layers.items()}
    refs = data["refs"][:4]
    gram = Counter()
    # Each seam contributes once to C^T C.
    names, links, parity = screen_patch.read()
    for n in names[parity == 0]:
        for row in ports.get(n, []):
            if row:
                for i in row:
                    for j in row:
                        gram[i, j] += row[i] * row[j]
    rows = []
    for ref, t, i, j in [
        (2388, 2372, 1, 2),
        (2388, 3673, 1, 2),
        (2383, 2372, 2, 2),
        (2383, 3673, 2, 2),
        (2388, 3677, 1, 2),
        (2388, 4008, 2, 1),
    ]:
        delta = layers[t] - layers[ref]
        assert np.array_equal(delta[0], delta[1])
        rows.append(
            dict(
                home=ref,
                target=t,
                vector=delta[0].tolist(),
                range_square=int(delta[0] @ delta[0]) // 2,
                legs=[
                    first(ports, areas, gram, x, y, i, j)
                    for x, y in zip(marks[ref], marks[t], strict=True)
                ],
            )
        )
    return dict(
        release=data["release"],
        manifest=data["manifest_sha256"],
        registration=screen_patch.PIN,
        survey=screen_inputs.EXTRACT,
        area_histogram={
            str(k): v for k, v in sorted(Counter(a for a in areas if a > 0).items())
        },
        ranks={str(k): v for k, v in sorted(Counter(degree.values()).items())},
        exterior_marks=[
            n
            for n in degree
            if any(areas[a] < 0 for row in ports[n] if row for a in row)
        ],
        prompt=survey(ports, areas, marks, refs, degree),
        witnesses={str(k): marks[k] for k in (2388, 2383, 2372, 3673, 3677, 4008)},
        matched_column=[data["columns"][data["ids"].index(h)][1] for h in (2372, 3673)],
        timing=rows,
    )


if __name__ == "__main__":
    print(json.dumps(report(), indent=2))
