"""Nine local charge cuts and successively larger measured apertures."""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import sympy as sp

from ...camera_release import measure
from ..network import require

HERE = Path(__file__).parent
PARENT = HERE.parent / "record.json"
PIN = "6c3cbd55a030a6bad982a5f00db11fceb2d280db13d431bb16620f40a1b2f4be"
OUTPUT = HERE / "floors.json"
SCALE = 10**8


def survey():
    data = PARENT.read_bytes()
    require(sha256(data).hexdigest() == PIN, "changed source")
    src = json.loads(data)["level202"]
    archive = measure.camera.load_camera()
    graph = measure.inventory(archive)
    require(src["scale"] == SCALE and src["run"] == "level202-r7904", "reference")
    return src, archive, graph


def charges(sector):
    """Raw thirds by position, conditional probability numerator out of 162."""
    for a, b, c, m in product(range(3), repeat=4):
        q = [1] * 9
        for i, k in enumerate((a, b, c)):
            upper = (m == i) if sector == 0 else (m != i)
            q[3 * i + k] = 0 if upper else -3
        require(sum(q) == 3 * sector, "charge class")
        yield (1, 4, 1)[m], q


def geometry(sites, archive, g):
    nodes = list(sites)
    for depth in range(6):
        unknown = [archive[i].peers.count(None) for i in nodes]
        require(
            all(g.degree(i) + n <= 3 for i, n in zip(nodes, unknown)), "degree limit"
        )
        require(depth or not any(unknown), "complete inner slots")
        # Grant all unobserved slots an independent outward current.
        L = sp.diag(*[g.degree(i) + n for i, n in zip(nodes, unknown)])
        for a, b in g.subgraph(nodes).edges():
            x, y = nodes.index(a), nodes.index(b)
            L[x, y] = L[y, x] = -1
        G = L.inv(method="DM")
        require(G == G.T and L * G == sp.eye(len(nodes)), "dual solutions")
        yield nodes, G, sum(unknown)
        nodes = nodes + sorted({j for i in nodes for j in g[i]} - set(nodes))


def prices(G, nodes, probes, sector):
    """Vector of minimum whole prices for each choice of exterior site."""
    pos = [nodes.index(p) for p in probes] if len(nodes) > 9 else []
    for weight, raw in charges(sector):
        q = sp.Matrix(raw)
        core = (q.T * G[:9, :9] * q)[0]
        values = [
            F(core - 6 * sector * (G[k, :9] * q)[0] + 9 * sector * G[k, k]) / 18
            for k in pos
        ]
        yield weight, values or [F(core) / 18]


def mean(w):
    return sum(p * x for (p, _), x in zip(charges(0), w, strict=True)) / 162


def band(x):
    return [int(x * SCALE // 1), int(-((-x) * SCALE // 1))]


def panel(layout, archive, g):
    s = layout["sites"]
    outside = sorted({j for i in s for j in g[i]} - set(s))
    top = [r["probe"] for r in layout["probes"]]
    require(
        len(outside) == 8 and len(set(top)) == 3 and set(top) <= set(outside),
        "return choices",
    )
    probes = top + sorted(set(outside) - set(top))
    levels = []
    prev = None
    for depth, (nodes, G, unknown) in enumerate(geometry(s, archive, g)):
        matrix = [[v for _, v in prices(G, nodes, probes, k)] for k in range(2)]
        require(all(min(row) > 0 for bank in matrix for row in bank), "positive")
        if prev:
            for old, new in zip(prev, matrix):
                for a, b in zip(old, new):
                    require(
                        all(y >= a[i % len(a)] for i, y in enumerate(b)),
                        "nested cut prices",
                    )
        else:
            basic = [[row[0] for row in block] for block in matrix]
            A, B = map(mean, basic)
        prev = matrix
        restricted, wide = (
            [mean([min(r[:size]) for r in bank]) for bank in matrix] for size in (3, 8)
        )
        levels.append(
            dict(
                distance=depth,
                owners=len(nodes),
                granted_slots=unknown,
                three=list(map(band, restricted)),
                eight=list(map(band, wide)),
                gap_three=band(restricted[0] - restricted[1]),
                gap_eight=band(wide[0] - wide[1]),
            )
        )
        if depth == 1:
            increments = [min(row) - x for row, x in zip(matrix[1], basic[1])]
            extra = mean(increments)
            require(min(increments) > 0 and extra > A - B > 0, "charged allowance")
            entry = dict(
                minimum_increment=str(min(increments)),
                average=str(extra),
                gap=band(A - B - extra),
                increments=[band(x) for x in increments],
            )
    lower_n = F(layout["gradient_N_P"][0][0], SCALE)
    upper_np = F(max(row["gradient_N_minus_P"][1] for row in layout["probes"]), SCALE)
    lower_p = lower_n - upper_np
    require(
        A < lower_n and B + F(1, 4) < lower_p and A - B < F(1, 4), "mean allocation"
    )
    require(all(x["gap_eight"][0] > 0 for x in levels), "expanded control")
    return dict(
        sites=s,
        returns=probes,
        nine=list(map(str, (A, B, A - B))),
        quarter=dict(
            minimum_remainders=[band(lower_n - A), band(lower_p - B - F(1, 4))],
            gap=band(A - B - F(1, 4)),
        ),
        charged=entry,
        cuts=levels,
    )


def audit():
    src, archive, g = survey()
    layouts = [panel(w, archive, g) for w in src["layouts"]]
    require(
        [
            [int(s["gap_three"][0] > 0) - int(s["gap_three"][1] < 0) for s in w["cuts"]]
            for w in layouts
        ]
        == [[1, 1, 1, 1, -1, -1], [1, 1, 1, 1, 1, -1]],
        "apertures",
    )
    return dict(
        release=src["release"],
        run=src["run"],
        manifest_sha256=src["manifest_sha256"],
        parent_sha256=PIN,
        scale=SCALE,
        layouts=layouts,
    )


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--create", action="store_true")
    create = cli.parse_args().create
    data = audit()
    text = json.dumps(data, indent=1) + "\n"
    if create:
        with OUTPUT.open("x") as f:
            f.write(text)
    else:
        require(OUTPUT.read_text() == text, "changed record")
    for row in data["layouts"]:
        print(
            "Nine",
            row["nine"],
            "one ring",
            row["charged"]["gap"],
            "five rings",
            row["cuts"][-1]["gap_three"],
        )
