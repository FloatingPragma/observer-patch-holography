"""Can one exchange score replace all 45 product constraints on the endpoint?"""

import argparse
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
from math import isqrt
from pathlib import Path

import networkx as nx
import numpy as np
import sympy as sp

from ..uniform_release import join
from ..uniform_release.measure import (
    END,
    NEUTRAL,
    MANIFESTS,
    Calendar,
    Meter,
    columns,
    compile_words,
    enrollment,
    launch,
    native_columns,
    opening_tree,
    require,
    template,
)

HERE = Path(__file__).resolve().parent
RELEASE = HERE.parent / "uniform_release"
DEFICIT = F(1, 10**6)
SCALE = 10**12
ASSIGNMENTS = list(product(range(3), repeat=4))


def root(x, up=False):
    z = F(isqrt((x * SCALE**2) // 1), SCALE)
    require(z * z <= x < (z + F(1, SCALE)) ** 2, "Directed square root")
    return z + F(int(up), SCALE)


def exact(x):
    return dict(value=str(x), decimal=round(float(x), 13))


def gap():
    a = np.array(ASSIGNMENTS)
    adj = ((a[:, None] != a).sum(axis=2) == 1).astype(int)
    # Orthogonal tensor eigenbasis using three integral local contrasts.
    local = np.array([[1, 1, 1], [1, -1, 0], [1, 1, -2]])
    basis = np.array([[np.prod(local[r, t]) for t in a] for r in a])
    val = 8 - 3 * (a != 0).sum(axis=1)
    gram = basis @ basis.T
    require(
        np.all(gram == np.diag(gram.diagonal()))
        and gram.diagonal().min() > 0
        and np.all(basis @ adj == val[:, None] * basis)
        and val[0] == 8
        and max(val[1:]) == 5,
        "Full spectral certificate",
    )
    return adj


def spectrum(c):
    a = sp.Matrix(list(c.area))
    A = sp.diag(*a)
    C = sp.Matrix(c.C)
    L = C.T * C
    # For a moving eigenvector a^T x = 0. On [11/10,9] omega >= 1.
    for bound in [L - A * sp.Rational(11, 10) + a * a.T, 9 * A - L]:
        B, P = bound.LDLdecomposition(hermitian=False)
        require(B * P * B.T == bound and min(P.diagonal()) > 0, "Mode gap")
    require(F(11, 10) * (1 - F(11, 360)) > 1, "Frequency lower bound")


def detector(g, c, meter, drives):
    tree = opening_tree(g)
    T = columns(g, tree, END)
    identity = np.eye(10, dtype=int)
    # No input impulse or opening field. These are the ten final source
    # columns. Their differences are the response of the terminal detector.
    e, b = launch(c, 0 * identity[0], identity, T, np.zeros_like(drives), drives)
    grad = meter.exact[list(END)] @ c.D * F(1, meter.den)
    # Remove the common reference column before checking divergence.
    ei = e - grad
    ei = ei - ei[0]
    bi = b - b[0]
    require(not np.any(ei @ c.D.T), "Purely transverse differences")
    docs, lengths = {}, {}
    for i, j in combinations(range(10), 2):
        # After swapping, the new charge at i is the old one at j.
        diff = drives[:, i] - drives[:, j]
        events = np.stack((diff, -diff), axis=1)
        a, z = END[i], END[j]
        replay = compile_words(g, (a, z), events)
        path = nx.shortest_path(tree, a, z)
        current = np.zeros(len(g.edges), dtype=int)
        for u, v in zip(path, path[1:]):
            current[sorted(g.edges).index(tuple(sorted((u, v))))] = 1 if u < v else -1
        require(np.array_equal(current, T[i] - T[j]), "Whole swap on the source tree")
        # Replay one unit of the difference directly at times 0..10.
        E = current.astype(object)
        B = np.zeros(len(c.area), dtype=object)
        for t in range(11):
            E += diff[t]
            if t < 10:
                B -= ((E @ c.C) / c.area) * F(1, 3)
                E += (B @ c.C.T) * F(1, 3)
        U = E - grad[i] + grad[j]
        require(
            np.array_equal(U, ei[i] - ei[j]) and np.array_equal(B, bi[i] - bi[j]),
            "Difference transfer",
        )
        val = sum(U * U) + sum(c.area * B * B) - F(1, 3) * sum((U @ c.C) * B)
        require(val >= 0, "Residual norm")
        docs[f"{a},{z}"] = dict(
            path=path,
            tree_exchanges=2 * len(path) - 3,
            unit_squared_norm=str(val),
            **replay,
        )
        lengths[a, z] = lengths[z, a] = val
    return lengths, docs


def rival(g, m, x, adj, s):
    # The cheaper coherent counterexample of uniform_release/AUDIT.md.
    sites = [
        (9, 37, 78, 10, 36, 74, 6, 7, 20, 39),
        (37, 39, 78, 6, 7, 20, 8, 10, 11, 9),
    ][s]
    require(not nx.is_connected(g.subgraph(sites[:9])), "Rival layout")
    G = m.exact[np.ix_(sites, sites)]
    h = ((x @ G) * x).sum(axis=1) * F(1, 18 * m.den)
    z = []
    for i, t in enumerate(ASSIGNMENTS):
        group = range(t[3], 81, 3)
        val = h[i] + 2 * sum(h[k] for k in group) / 27
        for j in range(3):
            val -= sum(h[k] for k in group if ASSIGNMENTS[k][j] == t[j]) / 9
        z.append(val)
    p = [(1 - F(4, 5) * a / max(z)) / 81 for a in z]
    require(sum(p) == 1 and min(p) > 0, "Rival masses")
    ceiling = sum(root(p[i] * p[j], True) for i, j in zip(*np.where(adj)))
    cost = p @ h
    require(
        ceiling < 8 - DEFICIT and cost < (F(58, 100), F(592, 1000))[s], "Adverse price"
    )
    return dict(score_upper=exact(ceiling), work=exact(cost))


def arm(g, m, adj, norms, record, s, floor):
    layout = (NEUTRAL, END)[s]
    require(tuple(record["layout"]) == layout and record["charge"] == s, "Placement")
    x = template()
    if not s:
        x = np.where(x == 1, 1, -3 - x)
    require(
        np.array_equal(adj, (x[:, None] != x).sum(axis=2) == 2)
        and np.all(x.clip(min=0).sum(axis=1) == 6)
        and np.all(x.sum(axis=1) == 0),
        "Eligible exchanges and total variation",
    )
    losses = []
    for i, j in zip(*np.where(adj)):
        a, b = np.flatnonzero(x[i] != x[j])
        require(x[i, a] == x[j, b] and x[i, b] == x[j, a], "One swap")
        price = norms[layout[a], layout[b]] * int(x[i, a] - x[i, b]) ** 2
        # Difference of two freely rotated displacements, norm at most twice
        # that of the difference. 4/(4*kappa*omega) <= 1/18.
        losses.append(price / 18)
    require(len(losses) == 648, "Eight neighbours per assignment")
    deficit = sum(losses) / 81
    price = F(record["released_work"])
    require(0 < deficit < DEFICIT, "Detector resolution")

    def bound(d):
        diff = root(floor * (1 - d / 3)) - root(12 * d / 3, True)
        require(diff > 0, "Positive root margin")
        return diff**2

    limit = bound(DEFICIT)
    require(limit - price > (F(13, 1000), F(4, 1000))[s], "Separation")
    return dict(
        directed_edges=len(losses),
        deficit_upper=exact(deficit),
        common_threshold_slack=exact(DEFICIT - deficit),
        original_work=exact(price),
        uniform_disconnected_floor=exact(floor),
        disconnected_at_common_threshold=exact(limit),
        margin=exact(limit - price),
        disconnected_at_source_bound=exact(bound(deficit)),
        rival=rival(g, m, x, adj, s),
    )


def result(archive, ldc):
    join.check()
    g = enrollment(archive)
    cal = Calendar(g, archive)
    m = Meter(g)
    source = json.loads((RELEASE / "readings.json").read_text())
    material = native_columns(ldc)
    require(
        source["level1_manifest_sha256"] == MANIFESTS["level1"]
        and cal.digest == source["sphere_sha256"]
        and all(material[k] == source[k] for k in ("wasm_sha256", "reader_sha256")),
        "Same wiring, field and native exchange",
    )
    adj = gap()
    spectrum(cal)
    raw = (RELEASE / "word.json").read_bytes()
    word = json.loads(raw)
    require(tuple(word["addresses"]) == END, "Output order")
    impulse = np.array(word["post"]) @ cal.C.T
    require(compile_words(g, END, impulse) == source["after_movement"], "Same launch")
    lengths, docs = detector(g, cal, m, impulse)
    r = m.exact.diagonal()
    require(
        (r[:, None] + r[None, :] - 2 * m.exact).max() < 6 * m.den, "Resistance bound"
    )
    out = dict(
        release=source["release"],
        level1_manifest_sha256=MANIFESTS["level1"],
        sphere_sha256=cal.digest,
        wasm_sha256=material["wasm_sha256"],
        closing_sha256=sha256(raw).hexdigest(),
        comparisons=docs,
        common_score_threshold=str(8 - DEFICIT),
    )
    for s, (name, slug) in enumerate(
        [("neutral", "neutral_floor"), ("positive", "charged_floor")]
    ):
        j = json.loads((HERE.parent / slug / "readings.json").read_text())
        floor = F((j if s else j["equal"])["minimum_work"])
        out[name] = arm(g, m, adj, lengths, source["outcomes"][s * 3], s, floor)
        print(name, json.dumps(out[name], indent=2))
    return out


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", type=Path, required=True)
    p.add_argument("--ldc", type=Path)
    p.add_argument("--write", action="store_true")
    opt = p.parse_args()
    data = json.dumps(result(opt.archive, opt.ldc), indent=2) + "\n"
    dest = HERE / "readings.json"
    if opt.write:
        dest.write_text(data)
    else:
        require(dest.read_text() == data, "Report changed")
