"""Read six directional wave responses twice on the same returned source."""

import json
import sys
from fractions import Fraction as F
from hashlib import sha256
from pathlib import Path

import sympy as sp

from ..row_27 import rail_match
from . import face_derivative as fd

OUT = Path(__file__).with_suffix(".json")
PATCH = OUT.with_name("surface_patch.json")
DIGEST = "29b0c95afd4faf139e1c3b8bc85570610e3556f45b2db834f39463c239b0084f"
OTHER = "da2481fb5502cd5e7dfe3a99d7962a596a7ad33af50034299f46ba4a97ee5c07"
# Order fixed by the receiving face. No fitted distances.
SITE = (7764, 7767, 7765, 7786, 7787, 7784)
RIM = tuple(
    fd.bs.pw.iw.wave.link(i, j) for i, j in zip(SITE, SITE[1:] + SITE[:1], strict=True)
)


def setup(level):
    p, labels, e, pairs, bk, *_ = fd.setup(level)
    g = p.chart
    raw = PATCH.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    rows = {a: xyz for a, *xyz in json.loads(raw)}
    assert len(rows) == 52 and rows.keys().isdisjoint(g.rows)
    g.rows.update(rows)
    f = g.index[bk[::-1]]
    assert g.boundary[f] == sorted(RIM)
    # Final magnetic read needs six input curls, hence five outer rings.
    seen = front = {f}
    sizes = [1]
    for _ in range(5):
        front = {g.face(b, a) for i in front for a, b in g.boundary[i]} - seen
        seen = seen | front
        sizes.append(len(front))
    assert seen == set(range(len(g.area)))
    assert rows.keys() <= g.visited
    return p, labels, e, pairs, f, sizes


def verify_archive(path):
    """Optional bounded check of the signed neighbour order on either mounted slice."""
    import numpy as np

    pin = sha256(path.read_bytes()).hexdigest()
    assert pin in (json.loads(fd.OUT.read_text())["manifest"], OTHER)
    root = path.parent / "material"
    n = json.loads((root / "geometry.json").read_bytes())["owners"]

    def read(name, kind, width):
        return np.memmap(root / name, mode="r", dtype=kind, shape=(n, width))

    rows = setup(0)[0].chart.rows
    ids = np.array(sorted(rows), dtype=np.uint64)
    keys = read("keys.u64", "<u8", 1)[:, 0]
    loc = np.searchsorted(keys, ids)
    assert np.array_equal(keys[loc], ids)
    flags = read("rows.u8", "u1", 48)[loc]
    assert read("core-mask.u8", "u1", 1)[loc].all() and (flags[:, 47] == 1).all()
    actual = keys[read("neighbors.u32", "<u4", 3)[loc]].astype(np.int64)
    actual[(flags[:, 4:7] >> 4) == 3] *= -1
    assert np.array_equal(actual, [rows[int(i)] for i in ids])
    print(pin, len(ids), "signed rows verified")


def neighbours(g):
    return [g.index[d[::-1]] for d in RIM]


def probes(g, e, z):
    """One extra field write on each marked and blank post-return copy."""
    other = neighbours(g)
    assert len(set(other)) == 6
    blank, _ = fd.bs.fr.balance.step(g, (e, z))
    send = []
    for i, j in enumerate(other):
        k = (i + 3) % 6
        assert all(g.index[d[::-1]] != other[k] for d in g.boundary[j])
        assert [d for d in g.boundary[j] if d[::-1] in RIM] == [RIM[i][::-1]]
        pilot = e.copy()
        for d in g.boundary[j]:
            fd.bs.fr.outside.add(pilot, d, 1)
        marked, _ = fd.bs.fr.balance.step(g, (pilot, z))
        send.append(marked[RIM[k]] - blank[RIM[k]])
    return send


def read(level):
    """Only the last centre magnetic answer uses the sixth update."""
    p, labels, e, pairs, f, sizes = setup(level)
    g = p.chart
    o = g.index[RIM[4][::-1]]
    z = [F()] * len(g.area)
    start = labels.copy()
    cost, _ = fd.bs.launch(p, labels, e, z, pairs)
    readings = []
    centre = [F()]
    opposite = [F()]
    for k in range(6):
        readings.append([e[d] for d in RIM])
        e, z = fd.bs.fr.balance.step(g, (e, z))
        centre.append(3 * g.area[f] * z[f])
        if k < 3:
            opposite.append(3 * g.area[o] * z[o])
        if k == 2:
            back, _ = fd.bs.launch(p, labels, e, z, pairs)
            assert labels == start and cost + back == ["0"] * 6
            transfers = probes(g, e, z)
    return readings, centre, opposite, transfers, sizes


def solve(rows, values):
    """Exact rank, coefficients and maximum absolute row sum of the inverse."""
    matrix = sp.Matrix(rows)
    inverse = matrix.inv()
    solution = inverse * sp.Matrix(values)
    return (
        list(map(F, solution)),
        F(matrix.det()),
        F(max(sum(abs(x) for x in row) for row in inverse.tolist())),
    )


def infer(rim, b, c):
    """Local input/output data only. Each magnetic channel may have its own gain."""
    a, det6, bound = solve(rim, [b[i] - b[i + 1] for i in range(6)])
    rate, det2, _ = solve(
        [[b[i], -c[i]] for i in (1, 2)],
        [rim[i][4] - rim[i - 1][4] for i in (1, 2)],
    )
    # In the opposite-pair model, the first three writes predict the next three.
    short = [[r[j] + r[j + 3] for j in range(3)] for r in rim[:3]]
    early, det3, _ = solve(short, [b[i] - b[i + 1] for i in range(3)])
    prediction = [b[3]]
    for r in rim[3:]:
        prediction.append(
            prediction[-1] - sum(x * y for x, y in zip(early * 2, r, strict=True))
        )
    return {
        "six": a,
        "early": early,
        "beta": rate,
        "det6": det6,
        "det3": det3,
        "det2": det2,
        "norm": bound,
        "future": prediction[1:],
        "third_KB": rim[2][4] + rate[0] * b[3] - rate[1] * c[3],
        "optical": [rate[0] * x for x in a],
    }


def affine(v):
    """Upper triangle and determinant in the stated two-coordinate chart."""
    x, y, z = [(v[i] + v[i + 3]) / 2 for i in range(3)]
    return [x + z, -z, y + z, x * y + y * z + z * x]


def trial(level):
    e, b, c, check, sizes = read(level)
    q = infer(e, b, c)
    assert q["future"] == b[4:] and q["third_KB"] == e[3][4]
    assert q["optical"] == check
    return {
        "m": level,
        "rings": sizes,
        "rim": e,
        "centre": b,
        "across": c,
        "recovery": q,
        "electric_probe": check,
        "optical_matrix": affine(check),
        "centre_response": sum(x * x for x in b[1:4]),
    }


def report():
    return {
        "chart_sha256": rail_match.CHART,
        "extension_sha256": DIGEST,
        "manifest": json.loads(fd.OUT.read_text())["manifest"],
        "rim": RIM,
        "launches": [trial(i) for i in (-1, 0, 1)],
    }


if __name__ == "__main__":
    if len(sys.argv) > 1:
        for manifest in sys.argv[1:]:
            verify_archive(Path(manifest))
    else:
        OUT.write_text(json.dumps(report(), indent=2, default=str) + "\n")
