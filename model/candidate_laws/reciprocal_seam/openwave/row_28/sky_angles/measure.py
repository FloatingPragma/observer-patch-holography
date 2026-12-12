"""Angular response of a six-side electric listener on the two-cut aperture."""

from collections import Counter
from fractions import Fraction as F
import json
from math import lcm
from pathlib import Path
from types import SimpleNamespace

import numpy as np
from scipy.sparse import csr_matrix

from ..clock_ring import measure as ring

HERE = Path(__file__).resolve().parent
LAST = 5
CX = (2, 1, -1, -2, -1, 1)
CY = (0, 1, 1, 0, -1, -1)
STUDY = (41, 16, 19, 17, 15, 18, 5, 13, 35, 0)
AUX = (-1, 0, 1, 2, 3)


def trials(C):
    extra = [C[:, j] + a * C[:, 0] for j in (13, 17) for a in AUX]
    return np.column_stack([C, -C, np.zeros(len(C)), *extra])


def rim(col, count):
    if count != 6 or len(col) != 6:
        return []
    follow = {e[int(k < 0)]: e[int(k > 0)] for e, k in col.items()}
    order = [min(follow)]
    for _ in range(5):
        order.append(follow[order[-1]])
    assert len(set(order)) == 6 and follow[order[-1]] == order[0]
    return [tuple(sorted(e)) for e in zip(order, order[1:] + order[:1], strict=True)]


def response(cols, corners, edges):
    C = np.array([[face.get(e, 0) for face in cols] for e in edges])
    refs = json.loads((ring.survey.HERE / "readings.json").read_text())
    mod = ring.LDC / "science/sphere_light/light.py"
    assert ring.digest(mod) == refs["engines"]["sphere_light/light.py"]
    chart = SimpleNamespace(C=csr_matrix(C), area=lambda _: np.array(corners) / 6)
    step = ring.old.load(mod).Stepper(chart)
    assert step.h == 1 / 3
    n = len(cols)
    # Launch both orientations and the parked control on identical copies.
    field = trials(C)
    b = np.zeros((n, field.shape[1]))
    # Integer-scaled face recurrence. Each column is one unit circulation.
    scale = lcm(*(3 * k for k in corners))
    update = 2 * scale * np.eye(n, dtype=int) - (
        2 * scale // (3 * np.array(corners)[:, None])
    ) * (C.T @ C)
    rows = [[(j, int(row[j])) for j in np.flatnonzero(row)] for row in update]
    cur = np.eye(n, dtype=object)
    prev = cur.copy()
    raw = []
    for t in range(LAST + 1):
        electric = np.array(
            [sum(int(row[j]) * cur[j] for j in np.flatnonzero(row)) for row in C],
            dtype=object,
        )
        assert electric.shape == C.shape
        raw.append(electric)
        real = np.asarray(electric / scale**t, dtype=float)
        np.testing.assert_allclose(field, trials(real), atol=1e-12, rtol=0)
        if t == LAST:
            break
        step.step(field, b)
        nxt = np.array([sum(a * cur[j] for j, a in row) for row in rows]) - scale * prev
        prev, cur = scale * cur, nxt
    return raw, scale, ring.digest(mod)


def axis(rims, cols, i, j):
    sides = [k for k, e in enumerate(rims[i]) if e in cols[j]]
    assert len(sides) == 1
    return sides[0]


def baselines(rims, cols):
    for i, rim_i in rims.items():
        peers = [
            next((j for j in rims if j != i and e in cols[j]), None) for e in rim_i
        ]
        for j, k in zip(peers[:3], peers[3:], strict=True):
            if j is not None and k is not None and j != k:
                yield (j, i, k)


def decode(traces):
    # sqrt(3) cot(angle) is rational in the six signed changes.
    if any(not row for row in traces):
        return "unseen", None
    u, v = zip(*[r["moment"] for r in traces])
    if 0 in v or not u[1] or min(v) < 0 < max(v):
        return "axial, transverse or inconsistent side", None
    a, m, b = [F(s, abs(t)) for s, t in zip(u, v, strict=True)]
    g = (a + b) / (2 * m)
    k2 = (a - b) ** 2 / (4 * (3 + m * m))
    values = dict(
        cot_times_root_three=list(map(str, (a, m, b))),
        cosh=str(g),
        shift_squared=str(k2),
    )
    if a <= b:
        return "wrong direction", values
    if g < 1:
        return "below one", values
    if g == 1:
        return "flat", values
    z = (g * g - 1) / k2
    values["radial_fraction_squared"] = str(z)
    if z == 1:
        return "boundary", values
    return ("interior" if z < 1 else "beyond"), values


def detector():
    _, edges, cols, corners, _ = ring.aperture()
    _, _, depth = ring.survey.restore()
    edge_idx = {e: j for j, e in enumerate(edges)}
    raw, scale, engine = response(cols, corners, edges)
    rims = {i: r for i, col in enumerate(cols) if (r := rim(col, corners[i]))}

    def first(i, src, start, aux=0):
        ordered = rims[i][start:] + rims[i][:start]
        for t, data in enumerate(raw):
            if t + 1 >= 2 * (ring.survey.DEPTH + 1) - depth[i] - max(
                depth[src], depth[0] if aux else 0
            ):
                break
            signals = [
                -cols[i][e] * (data[edge_idx[e], src] + aux * data[edge_idx[e], 0])
                for e in ordered
            ]
            if not any(signals):
                continue
            u, v = [
                sum(x * y for x, y in zip(k, signals, strict=True)) for k in (CX, CY)
            ]
            if u == v == 0:
                return None
            return dict(
                t=t, moment=[u, v], sides=[str(F(z, scale**t)) for z in signals]
            )
        return None

    return cols, corners, scale, engine, rims, first


def measure():
    cols, corners, scale, engine, rims, first = detector()
    tally = Counter()
    matches = []
    lines = list(baselines(rims, cols))
    repeats = []
    separate = Counter()
    for a, i, b in lines:
        other = []
        axes = [
            axis(rims, cols, a, i),
            axis(rims, cols, i, b),
            (axis(rims, cols, b, i) + 3) % 6,
        ]
        for src in range(len(cols)):
            if src in (a, i, b):
                continue
            traces = [first(x, src, j) for x, j in zip((a, i, b), axes, strict=True)]
            kind, values = decode(traces)
            tally[kind] += 1
            if all(not (set(cols[src]) & set(cols[x])) for x in (a, i, b)):
                separate[kind] += 1
            if values:
                other.append((src, kind, values["cosh"]))
                reverse = [
                    dict(moment=[-x for x in row["moment"]]) for row in traces[::-1]
                ]
                rkind, rv = decode(reverse)
                assert rkind == kind and rv["cosh"] == values["cosh"]
            if kind == "boundary":
                matches.append(
                    dict(
                        stations=[a, i, b],
                        source=src,
                        axes=axes,
                        readings=traces,
                        **values,
                        source_overlap=[
                            len(set(cols[src]) & set(cols[s])) for s in (a, i, b)
                        ],
                    )
                )
        if any(k == "boundary" for _, k, _ in other):
            repeats.append(dict(line=[a, i, b], other=other))
    controls = []
    for hit in matches:
        src = hit["source"]
        assert not set(cols[src]) & set(cols[0])
        for aux in AUX:
            rows = [
                first(x, src, j, aux)
                for x, j in zip(hit["stations"], hit["axes"], strict=True)
            ]
            kind, values = decode(rows)
            controls.append(
                dict(
                    stations=hit["stations"],
                    source=src,
                    aux=aux,
                    squared_norm=sum(v * v for v in cols[src].values())
                    + aux**2 * sum(v * v for v in cols[0].values()),
                    readings=rows,
                    kind=kind,
                    **values,
                )
            )
    check = {}
    for i, j, k in [
        (41, 16, 19),
        (16, 41, 19),
        (19, 41, 16),
        (17, 41, 16),
        (17, 41, 19),
        (41, 16, 15),
        (15, 16, 41),
        (41, 19, 18),
        (18, 19, 41),
        (16, 41, 15),
        (19, 41, 18),
    ]:
        r = first(i, k, axis(rims, cols, i, j))
        assert r
        check[f"{i} from {j} to {k}"] = r
    # Compare a fixed direction (other endpoint) with each single neighbouring hexagon.
    triangles = []
    for hit in matches:
        a, i, b = hit["stations"]
        for j in rims:
            if j not in (a, i, b, hit["source"]) and set(cols[j]) & set(cols[a]):
                vertices = []
                for u, v, w in [(a, i, j), (i, a, j), (j, a, i)]:
                    r = first(u, w, axis(rims, cols, u, v))
                    if r is None:
                        break
                    vertices.append(r)
                if len(vertices) == 3:
                    triangles.append(dict(vertices=[a, i, j], traces=vertices))
    ports = ring.survey.HERE / "ports.json"
    return dict(
        release="20261203-electric-seams-v1",
        manifests=json.loads(ports.read_text())["manifests"],
        survey_sha256=ring.digest(ports),
        engine_sha256=engine,
        faces=len(cols),
        hexagons=len(rims),
        stations={
            str(i): dict(
                corners=corners[i],
                seams=rims.get(i, sorted(cols[i])),
                shared={
                    str(j): len(set(cols[i]) & set(cols[j]))
                    for j in STUDY
                    if j != i and set(cols[i]) & set(cols[j])
                },
            )
            for i in STUDY
        },
        scale=scale,
        lines=lines,
        observer0=ring.survey.START,
        middle_has_observer0=[
            line for line in lines if any(ring.survey.START in e for e in rims[line[1]])
        ],
        tally=dict(sorted(tally.items())),
        disjoint_seams=dict(sorted(separate.items())),
        matches=matches,
        checks=check,
        repeats=repeats,
        controls=controls,
        triangles=triangles,
    )


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Use assertions for replay")
    print(json.dumps(measure(), indent=2))
