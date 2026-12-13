"""Replace the electric square by the common trace metric on a commissioned tree."""

from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
import json
import sys
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.linalg import expm

from ....reciprocal_seam.electric import repair_terms
from ....reciprocal_seam.openwave.row_14.camera_release import measure as camera

COLOUR = (1, 2, 4, 5, 7, 8)
WEAK = (0, 9, 3, 6)
SCALE = F(4, 3)
G = np.pi / 4


def cameras(mounted=False):
    raw = (camera.HERE / "record.json").read_bytes()
    assert (
        sha256(raw).hexdigest()
        == "65cb23cf38f6c7ad50a497b4b84a5dc16a1652e1a1bb845441c299422909d375"
    )
    record = json.loads(raw)
    pin = camera.PIN.read_bytes()
    assert sha256(pin).hexdigest() == record["camera_sha256"]
    owners = camera.camera.load_camera()
    graph = camera.inventory(owners)
    if mounted:
        archive = (
            Path("/Volumes/My Passport/OPH Universes/Reciprocal Seam")
            / record["release"]
            / "observations"
        )
        analysis, pairs = camera.camera.scan(owners)
        analysis["native"] = camera.camera.native(
            archive, owners, pairs, analysis["witnesses"]
        )
        assert json.loads(json.dumps(analysis)) == json.loads(pin)
    for a, w in zip(record["layouts"], json.loads(pin)["witnesses"], strict=True):
        sites = a["sites"] + [a["probe"]]
        tree = nx.Graph(
            (sites.index(i), sites.index(j))
            for i, j in w["core_edges"] + w["strict_links"]
        )
        assert nx.is_tree(tree) and len(tree) == 10
        assert {
            frozenset((sites.index(i), sites.index(j))) for i, j in w["strict_links"]
        } == {frozenset(WEAK[:2]), frozenset(WEAK[2:])}
        assert tuple(owners[i].material[0] for i in sites) == (
            2,
            1,
            1,
            0,
            1,
            1,
            2,
            1,
            1,
            0,
        )
        assert nx.utils.graphs_equal(
            nx.Graph(graph.subgraph(sites)),
            nx.relabel_nodes(tree, dict(enumerate(sites))),
        )
        cuts = {}
        for u, v in sorted(tuple(sorted(e)) for e in tree.edges):
            sub = tree.copy()
            sub.remove_edge(u, v)
            cuts[u, v] = set(tree) - nx.node_connected_component(sub, 9)
        yield cuts


def opening(cuts, edge):
    """Initial q and Y on the vacancy side, strict mean work in both accounts."""
    side = cuts[edge]
    vacancy = 9 if edge == (0, 9) else 3
    if vacancy not in side:
        side = set(range(10)) - side
    c = len(side.intersection(COLOUR))
    doubles = len(side.intersection({0, 6}))
    q, y = c - 3 * doubles, 2 * c - 6 * doubles
    terms = repair_terms(0, 6, q)
    for collar in {t.collar for t in terms}:
        a, b = [t for t in terms if t.collar == collar]
        assert (a.left, a.right) == (b.right, b.left) == (4, 5)
        assert a.amplitude == -b.amplitude and abs(F(a.amplitude)) == F(1, 2)
    electric = sum(F(t.amplitude) ** 2 * (t.flux**2 - q * q) / 18 for t in terms)
    common = SCALE * (F(3, 4) + F((y - 3) ** 2 - y**2, 60))
    return q, y, electric, common


def mean(side):
    """Independent exact check in the three odd colour pairs and two weak singlets."""
    c = [i for i, x in enumerate(COLOUR) if x in side]
    w = [i for i, x in enumerate(WEAK) if x in side]
    paired_c = sum(i // 2 == j // 2 for i, j in combinations(c, 2))
    paired_w = sum(i // 2 == j // 2 for i, j in combinations(w, 2))
    colour = F(len(c) * 4, 3) - paired_c - F(len(c) * (len(c) - 1), 6)
    weak = F(3, 4) * (len(w) - 2 * paired_w)
    return SCALE * (colour + weak + F((2 * len(c) - 3 * len(w)) ** 2, 60))


def determinant_basis(d):
    """Span alternating d-tuples twice, retaining every singlet and its exchanges."""
    eps = (
        np.cross(np.eye(3)[:, None], np.eye(3)[None])
        if d == 3
        else np.array([[0, 1], [-1, 0]])
    )
    both = np.outer(eps, eps).reshape((d,) * (2 * d))
    cols = []
    for subset in combinations(range(2 * d), d):
        if 0 in subset:
            perm = subset + tuple(i for i in range(2 * d) if i not in subset)
            cols.append(both.transpose(np.argsort(perm)).ravel())
    u, s, _ = np.linalg.svd(np.array(cols).T, full_matrices=False)
    rank = int(sum(s > 1e-10))
    assert rank == (5 if d == 3 else 2)
    b = u[:, :rank]
    v = both.ravel() / 2
    if d == 3:
        wedge = eps.reshape(9, 3) / np.sqrt(2)
        v = np.kron(np.kron(wedge, wedge), wedge) @ eps.ravel() / np.sqrt(6)
    assert abs(np.linalg.norm(b.T @ v) - 1) < 1e-12
    signs = {}
    for i, j in combinations(range(2 * d), 2):
        moved = b.reshape((d,) * (2 * d) + (rank,)).swapaxes(i, j).reshape(b.shape)
        signs[i, j] = b.T @ moved
        assert np.linalg.norm(b @ signs[i, j] - moved) < 1e-12
    return b.T @ v, signs


def contacts(cuts):
    """One fresh launch per contact. Different species require two address blocks."""
    c, sc = determinant_basis(3)
    w, sw = determinant_basis(2)
    v = np.kron(c, w)
    eye = np.eye(len(v))
    signs = {(COLOUR[i], COLOUR[j]): np.kron(s, np.eye(2)) for (i, j), s in sc.items()}
    signs.update(
        {
            tuple(sorted((WEAK[i], WEAK[j]))): np.kron(np.eye(5), s)
            for (i, j), s in sw.items()
        }
    )

    def price(side):
        c = len(side.intersection(COLOUR))
        w = len(side.intersection(WEAK))
        mat = (c * 4 / 3 + w * 3 / 4 + (2 * c - 3 * w) ** 2 / 60) * eye
        for (i, j), s in signs.items():
            if i in side and j in side:
                mat += s - eye / (3 if i in COLOUR else 2)
        assert abs(v @ mat @ v * float(SCALE) - float(mean(side))) < 1e-12
        return mat * float(SCALE)

    prices = {e: price(side) for e, side in cuts.items()}
    for e, side in cuts.items():
        other = side.symmetric_difference(e)
        idle = sum(m for j, m in prices.items() if e != j)
        if e in signs:
            wave, swap, active = v, signs[e], prices[e]
        else:
            wave = np.r_[v, v * 0]
            swap = np.kron([[0, 1], [1, 0]], eye)
            active = np.kron(np.diag([1, 0]), prices[e]) + np.kron(
                np.diag([0, 1]), price(other)
            )
            idle = np.kron(np.eye(2), idle)
        assert np.linalg.norm(swap @ idle - idle @ swap) < 1e-11
        assert np.linalg.norm(active @ idle - idle @ active) < 1e-11
        full = mean(other) - mean(side)
        assert abs(wave @ (swap @ active @ swap - active) @ wave - float(full)) < 1e-11
        kinetic = 6 * G * (np.eye(len(wave)) - swap)
        after = expm(-1j * (active + idle + kinetic) / 6) @ wave

        def delta(m):
            return float((after.conj() @ m @ after - wave @ m @ wave).real)

        assert abs(delta(idle)) < 1e-11 and abs(delta(active) + delta(kinetic)) < 1e-11
        yield (
            e,
            full,
            delta(active),
            float(wave @ kinetic @ wave),
            float((after.conj() @ kinetic @ after).real),
        )


def switching(cuts):
    """Weak pair 0,9 with a colour at 1. Basis indexed by colour at 1,0,9."""
    a = np.array([[-1, 0, 0], [0, 0, 1], [0, 1, 0]])
    b = np.array([[0, 1, 0], [1, 0, 0], [0, 0, -1]])
    # The pair is odd. The two mixed branches are obtained by B, then A.
    branches = [{}, {0: 1, 1: 0}, {0: 9, 9: 1, 1: 0}]
    costs = [
        sum(mean({p.get(i, i) for i in side}) for side in cuts.values())
        for p in branches
    ]
    diff = [x - costs[0] for x in costs]
    assert diff == [0, 2, F(8, 3)]
    d = np.diag([float(x) for x in diff])
    ka, kb = [6 * G * (np.eye(3) - m) for m in (a, b)]
    start = np.array([1, 0, 0])
    first = expm(-1j * (d + ka) / 6) @ start
    second = expm(-1j * (d + kb) / 6) @ first

    def read(w, m):
        return float((w.conj() @ m @ w).real)

    omega = np.hypot(G, 1 / 6)
    p = (G * np.sin(omega) / omega) ** 2
    assert abs(abs(second[1]) ** 2 - p) < 1e-13
    assert abs(read(second, d) - 2 * p) < 1e-13
    assert abs(read(second, a) + 1 - p) < 1e-13
    jump1 = read(first, kb - ka)
    jump2 = read(second, ka - kb)
    total = read(second, d + ka) - read(start, d + ka)
    assert abs(total - jump1 - jump2) < 1e-13
    assert abs(total - (2 - 6 * G) * p) < 1e-13
    # Control with a fixed sum of overlapping contacts changes the motion.
    fixed = d + ka + kb
    end = expm(-2j * fixed / 6) @ start
    assert abs(read(end, fixed) - read(start, fixed)) < 1e-13
    return [float(p), jump1, jump2, total, float(abs(end[2]) ** 2)]


def placements(cuts):
    """Equal placement weights only for averaging reports on the previous camera."""
    for pos in product(range(3), range(3, 6), range(6, 9)):
        m = 0
        n = [F(0)] * 3
        p = [F(0)] * 3
        for side in cuts.values():
            weak = [i for i, x in enumerate(pos) if x in side]
            if len(weak) == 2:
                assert weak == [1, 2]
                m += 1
            c = len(side) - len(weak)
            for i in range(3):
                n[i] += F((c - 3 * (len(weak) - (i in weak))) ** 2, 18)
                p[i] += F((c - 3 * (i in weak)) ** 2, 18)
        assert m >= 1
        yield m, n, p


def compare(cuts, weights):
    def avg(v):
        return sum(x * w for x, w in zip(v, weights, strict=True)) / sum(weights)

    return [(m, avg(n), avg(p)) for m, n, p in placements(cuts)]


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for cuts in cameras("--mounted" in sys.argv):
        print("strict", *[opening(cuts, e) for e in [(0, 9), (3, 6)]])
        print("post repair", sum(mean(s) for s in cuts.values()))
        for row in contacts(cuts):
            print(*row)
        print("switch", *switching(cuts))
        for weights in ((0, 1, 1), (1, 4, 1)):
            rows = compare(cuts, weights)
            print(
                "weak",
                weights,
                "electric N, P means",
                *(sum(col) / len(rows) for col in list(zip(*rows, strict=True))[1:]),
            )
            print(
                "cuts",
                sorted({m for m, _, _ in rows}),
                "N-P",
                sorted({n - p for _, n, p in rows}),
            )
