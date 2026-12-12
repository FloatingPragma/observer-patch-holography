"""Test a four-owner common port and its separation bounds on one complete sphere."""

import argparse
import functools
import json
import operator
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, pairwise, product
from math import cos, exp
from pathlib import Path

import networkx as nx
import numpy as np
import sympy as sp

from ....electric import CHARGE_THIRDS as Q
from ....particles.standard_model.quark_flavour import measure as twin
from ..paired_release.audit_controls import chart
from ..released_field.complete_sphere import MANIFESTS, Meter, enrollment, require

HERE = Path(__file__).resolve().parent
HOST = (0, 4, 9, 37)
SPLIT = (57, 77, 9, 37)
M = (2, -1, -1)
W = [F(i * i, 6) for i in M]
UP, DOWN = twin.UP, twin.DOWN
H, KAPPA = F(1, 3), 18


def norm2(x):
    return x @ x


def gradient(meter, edges, q):
    v = meter.exact @ np.array(q, dtype=object)
    return np.array([F(v[a] - v[b], meter.den) for a, b in edges], dtype=object)


def axes(g, sites):
    a, b, c, p = sites
    return [sorted(set(g[i]) - {j}) for i, j in [(a, b), (b, a), (c, p)]]


def linked(g, sites):
    tips = axes(g, sites)
    region = {*sites[:-1], *functools.reduce(operator.iadd, tips, [])}
    return nx.number_connected_components(g.subgraph(region))


def layouts(g):
    """Direct terminals, two retained neighbours per centre, probe off aperture."""
    for a, b in sorted(g.edges):
        if g.degree(a) != 3 or g.degree(b) != 3:
            continue
        ab = {*g[a], *g[b]}
        if len(ab) != 6:
            continue
        for c in sorted(g):
            if g.degree(c) != 3 or ab & {c, *g[c]}:
                continue
            for p in sorted(g[c]):
                if set(g[p]) & (ab | set(g[c])):
                    continue
                yield a, b, c, p


def shortest(g, sites):
    a, b, c, p = sites
    paths = [
        path
        for u, v in product((a, b), (c, p))
        for path in nx.all_shortest_paths(g, u, v)
    ]
    path = min(paths, key=lambda s: (len(s), s))
    tree = nx.Graph([(a, b), (c, p), *pairwise(path)])
    require(nx.is_tree(tree) and len(tree.edges) == len(path) + 1, "Paired tree")
    return tree


def record(sites, x):
    """0 = upper probe, 1 = lower probe. The minority agrees with the probe."""
    probe = x[sites[-1]]
    centres = [x[i] for i in sites[:3]]
    require(sorted([probe, *centres]) == [UP, UP, DOWN, DOWN], "Weak stock")
    return int(probe == DOWN), centres.index(probe)


def colour_sign(word):
    def eps(a, b, c):
        return 0 if len({a, b, c}) < 3 else (1 if (b - a) % 3 == 1 else -1)

    signs = 1
    missing = []
    for a, b in zip(word[0::2], word[1::2], strict=True):
        missing.append(6 - a - b)
        signs *= eps(missing[-1], a, b)
    return eps(*missing) * signs


class Direct(twin.Station):
    """Reuse the checked path swaps and facing cuts. Only two doubles initially."""

    def __init__(self, g, meter, data, sites, doubles):
        self.graph, self.meter, self.data = g, meter, data
        self.edges = sorted(g.edges)
        require(all(a < b for a, b in self.edges), "Edge orientation")
        self.order = {e: i for i, e in enumerate(self.edges)}
        self.sites = sites
        self.centres = sites[:3]
        self.probe = sites[-1]
        self.tree = shortest(g, sites)
        self.pairs = axes(g, sites)
        self.tips = functools.reduce(operator.iadd, self.pairs, [])
        self.apertures = [
            {c, *p} for c, p in zip(self.centres, self.pairs, strict=True)
        ]
        self.cuts = [
            [(u, v) for u in region for v in g[u] if v not in region]
            for region in self.apertures
        ]
        self.seed = [6 if i in doubles else int(i in self.tips) for i in g]
        self.q = np.array([Q[i] for i in self.seed], dtype=object)
        self.base = gradient(meter, self.edges, self.q)
        self.field = [int(v * meter.den) for v in self.base]
        require(
            sum(self.q) == 0 and len(set(self.tips + list(sites))) == 10,
            "Doubles and six distinct tips",
        )
        self.audit(self.seed, [0] * len(self.edges))

    def direct(self, word):
        a, b, c, p = self.sites
        x = self.seed.copy()
        for i, v in zip(self.tips, word, strict=True):
            x[i] = v
        out = Counter({(tuple(x), (0,) * len(self.edges), ()): colour_sign(word)})
        for u, v in [(a, b), (c, p)]:
            j, s = self.index(u, v)
            new = Counter()
            for (x, d, t), k in out.items():
                require({x[u], x[v]} == {0, 6}, "Strict service")
                for arm in self.data["repair"][x[u]][x[v]]:
                    y, r = list(x), list(d)
                    y[u], y[v] = arm["left"], arm["right"]
                    r[j] += s * arm["changeThirds"]
                    self.audit(y, r)
                    new[tuple(y), tuple(r), t + (arm["coin"], arm["collar"])] += (
                        k * arm["amplitudeHalves"]
                    )
            out = new
        require(twin.norm(out) == 16 and len(out) == 16, "All signed strict terms")
        return out

    def filters(self, source):
        _, b, c, _ = self.sites
        even, odd = Counter(), Counter()
        for obs, k in source.items():
            swap = self.swap(obs, self.path(b, c))
            self.audit(*swap[:2])
            for out, s in [(even, 1), (odd, -1)]:
                twin.add(out, obs, k)
                twin.add(out, swap, s * k)
        require((twin.norm(even), twin.norm(odd)) == (48, 16), "Herald completeness")
        return even, odd

    def port(self, source, detour=False):
        histories = defaultdict(list)
        for obs, k in source.items():
            x, _d, _r = obs
            sector, minority = record(self.sites, x)
            for u in self.centres:
                path = self.path(u, self.probe)
                if detour and u == 4:
                    path = (4, 8, 11, 9, 37)
                dest = self.swap(obs, path)
                self.audit(*dest[:2])
                y = dest[0]
                require(all(x[v] == y[v] for v in self.tips), "Returned tips")
                histories[dest].append((sector, minority, u, k))
        return histories

    def current(self, path):
        r = np.zeros(len(self.edges), dtype=int)
        for u, v in pairwise(path):
            j, s = self.index(u, v)
            r[j] += s
        return r


def rates(history):
    out = [Counter() for _ in range(4)]
    for dest, paths in history.items():
        for sector, i, u, k in paths:
            for box, key in zip(out, [(), (sector,), (u,), (i, sector)], strict=True):
                twin.add(box, (dest, key), k)
    den = sum(k * k for row in history.values() for *_, k in row) * 3
    return [F(twin.norm(box), den) for box in out]


def check(s):
    """Test the two-birth source, both heralds and all signs on the native columns."""
    signs = Counter()
    golden = None
    for word in twin.words():
        signs[colour_sign(word)] += 1
        direct = s.direct(word)
        even, odd = s.filters(direct)
        for source, m in [(direct, (1, -1, 0)), (even, M), (odd, (0, -1, 1))]:
            unique = {}
            for (x, d, t), k in source.items():
                key = record(s.sites, x)
                require(tuple(x[i] for i in s.tips) == word, "Returned colour word")
                require(
                    k == -colour_sign(word) * m[key[1]],
                    "Minority amplitude incl. signs",
                )
                require(unique.setdefault(key, d) == d, "Field independent of collar")
            history = s.port(source)
            require(
                rates(history) == [F(0), F(2, 9), F(1, 3), F(1, 3)],
                "Common, probe, arm and full assignment copy",
            )
            if m != M:
                continue
            require(
                len(history) == 24 and all(len(v) == 3 for v in history.values()),
                "All six returns per collar",
            )
            if golden is None:
                golden = unique
            require(
                golden == unique,
                "All 48 colour terms return with identical weak and field records",
            )
    require(signs == {-1: 24, 1: 24}, "Six-tip contraction")
    product_trial = {
        key: v for key, v in even.items() if record(s.sites, key[0]) == (0, 0)
    }
    require(rates(s.port(product_trial))[0] == F(1, 3), "Product reference")
    if s.sites == HOST:
        require(rates(s.port(even, True))[0] > 0, "Detour resolves ideal sharp links")
    R = np.array([s.current(s.path(u, s.probe)) for u in s.centres])
    deviations = {}
    offsets = []
    for (sector, i), d in golden.items():
        dev = F(3, 2) * np.array(
            (1 - 2 * sector) * (2 * R[i] - R.sum(axis=0)), dtype=object
        )
        deviations[sector, i] = dev
        offsets.append(s.base + np.array(d, dtype=object) - dev)
    require(
        all(np.array_equal(v, offsets[0]) for v in offsets),
        "Every complete electric difference",
    )
    return (
        R,
        deviations,
        offsets[0],
        rates(s.port(even, True))[0] if s.sites == HOST else None,
    )


def incidence(edges, n):
    D = np.zeros((n, len(edges)), dtype=int)
    for j, (a, b) in enumerate(edges):
        D[a, j], D[b, j] = 1, -1
    return D


class Calendar:
    def __init__(self, g, archive):
        sphere = archive / "level1/level1-seed2026120113.npz"
        self.digest = sha256(sphere.read_bytes()).hexdigest()
        require(
            self.digest
            == "7d8e08e1537ba838aebe0c90dc107acd0b1048e784758bcff4c1a42f4b3c0a1e",
            "Wrong dart order",
        )
        sides, sizes = chart(archive, g)
        self.area = np.array([F(n, 6) for n in sizes], dtype=object)
        self.C = np.zeros((len(sides), len(sizes)), dtype=int)
        self.D = incidence(sorted(g.edges), len(g))
        for j, e in enumerate(sorted(g.edges)):
            a, b = sides[e]
            self.C[j, a] += 1
            self.C[j, b] -= 1
        self.rank = sp.Matrix(self.C).rank()
        require(
            np.all(self.D @ self.C == 0) and self.rank == len(sides) - len(g) + 1 == 26,
            "Full cycle span",
        )
        K = self.C / np.sqrt(self.area.astype(float))
        values, v = np.linalg.eigh(K.T @ K)
        require(
            abs(values[0]) < 1e-11
            and values[1] > 1e-9
            and float(H) ** 2 * values[-1] < 4,
            "Stable vacuum",
        )
        w = values[1:]
        U = (K @ v[:, 1:]).T
        omega = np.sqrt(w * (1 - float(H) ** 2 * w / 4))
        self.cov = (U.T * (KAPPA / (2 * omega))) @ U
        modes = U / np.sqrt(2 * KAPPA * w * omega)[:, None]
        theta = 2 * np.arcsin(float(H) * np.sqrt(w) / 2)
        self.damping = (modes.T * (2 * np.sin(theta / 2) ** 2)) @ modes
        self.action = (
            float(H) / KAPPA * (np.eye(len(sides)) - U.T @ (U / w[:, None]))
            + (modes.T * (2 * np.sin(theta))) @ modes
        )

    def step(self, E):
        B = -H * (self.C.T @ E) / self.area
        E1 = E + H * (self.C @ B)
        require(np.array_equal(self.D @ E, self.D @ E1), "Gauss at one step")
        require(
            norm2(E1) + B @ (self.area * B) - H * B @ (self.C.T @ E1) == norm2(E),
            "Exact conserved work",
        )
        E0 = E1 - H * (self.C @ B)
        require(
            np.array_equal(E, E0) and np.all(B + H * (self.C.T @ E0) / self.area == 0),
            "Exact inverse",
        )
        return E1, B

    def compare(self, mean, dev):
        """Same common port before and after one free comparison. No face echo in between."""
        fields = {k: mean + d for k, d in dev.items()}
        released = {k: self.step(e) for k, e in fields.items()}
        # Each return y has three histories of relative coefficients 2,-1,-1.
        val = 0.0
        sharp = 0
        shifts = set()
        for s, i in dev:
            keys = [(s if j == i else 1 - s, j) for j in range(3)]
            for a, b in product(keys, repeat=2):
                coeff = M[a[1]] * M[b[1]]
                xi, yi = fields[a], fields[b]
                x, y = xi.astype(float), yi.astype(float)
                d = x - y
                damp = float(H) ** 2 * d @ self.cov @ d / (2 * KAPPA**2)
                phase = float(H) * (norm2(x) - norm2(y)) / (2 * KAPPA)
                require(
                    abs(damp - d @ self.damping @ d) < 1e-11
                    and abs(phase - (x @ self.action @ x - y @ self.action @ y) / 2)
                    < 1e-11,
                    "Independent one-step mode sum",
                )
                val += coeff * exp(-damp) * cos(phase)
                a1, b1 = released[a], released[b]
                shifts.add(max(abs(a1[1] - b1[1])))
                if np.array_equal(a1[1], b1[1]) and np.array_equal(
                    a1[0] - xi, b1[0] - yi
                ):
                    sharp += coeff
        require(val > 0 and sharp > 0, "Field distinguishes free step")
        return {
            "one_step_vacuum_probability": round(val / 108, 12),
            "sharp_record_probability": str(F(sharp, 108)),
            "largest_face_mean_differences": sorted(str(x) for x in shifts),
        }


def energies(s, calendar, R, dev, mean):
    qbar = np.array(
        [F(-3, 2) if i in s.sites else int(i in s.tips) for i in s.graph], dtype=object
    )
    optimal = gradient(s.meter, s.edges, qbar)
    d = {
        (i, j): nx.shortest_path_length(s.graph, u, v)
        for (i, u), (j, v) in combinations(enumerate(s.sites), 2)
    }
    L = len(s.tree.edges)
    matching = min(d[0, i] + d[tuple(sorted({1, 2, 3} - {i}))] for i in (1, 2, 3))
    require(matching == 2, "Two strict neighbours")
    joint_min = F(2 * L + matching, 24)
    cmin = sum(W[i] * W[j] * d[i, j] / 2 for i, j in combinations(range(3), 2))
    out = {"joint_variance_floor": joint_min, "conditional_variance_floor": cmin}
    for label, mu in [("native", mean), ("optimal_mean", optimal)]:
        require(np.array_equal(calendar.D @ mu, qbar), "Mean response")
        conditional = []
        for t in (0, 1):
            sub = [mu + dev[t, i] for i in range(3)]
            q1 = sum(W[i] * sub[i] for i in range(3))
            for i, f in enumerate(sub):
                charges = calendar.D @ f
                require(
                    charges[s.probe] == (-3 * t)
                    and all(
                        charges[u] + 2 == (2 if (t == 0) == (i == j) else -1)
                        for j, u in enumerate(s.centres)
                    ),
                    "Three charged readings",
                )
            energy = sum(W[i] * norm2(sub[i]) / 18 for i in range(3))
            relaxed = norm2(gradient(s.meter, s.edges, calendar.D @ q1)) / 18
            variance = energy - norm2(q1) / 18
            require(variance >= cmin and norm2(q1) / 18 >= relaxed, "Fixed probe bound")
            conditional.append(
                {"work": energy, "variance": variance, "relaxed_mean": relaxed}
            )
        joint = sum(x["work"] for x in conditional) / 2
        variance = joint - norm2(mu) / 18
        require(
            variance == joint_min and norm2(mu) >= norm2(optimal),
            "Saturated tree cost and gradient bound",
        )
        out[label] = {
            "charges_0_then_plus_one": conditional,
            "joint": joint,
            "variance": variance,
            "mean_gradient_min": norm2(optimal) / 18,
            "max_hops": int(12 * (joint - norm2(optimal) / 18) - 1),
            **calendar.compare(mu, dev),
        }
    return out


def trial(g, meter, data, calendar, sites):
    rows = []
    for i, j in product((0, 1), (2, 3)):
        doubles = [sites[i], sites[j]]
        s = Direct(g, meter, data, sites, doubles)
        R, dev, mean, detour = check(s)
        ans = energies(s, calendar, R, dev, mean)
        if not rows:
            report = {
                "terminals": sites,
                "colour_pairs": s.pairs,
                "components": linked(g, sites),
                "paths_to_probe": [s.path(u, s.probe) for u in s.centres],
                "face_curls": [
                    {j: int(y) for j, y in enumerate(x) if y} for x in R @ calendar.C
                ],
                "detour_sharp": detour,
                "tree_size": len(s.tree.edges),
                **{k: v for k, v in ans.items() if k != "native"},
            }
        require(
            ans["optimal_mean"] == report["optimal_mean"],
            "Orientation independent optimum",
        )
        rows.append(
            {"doubles": doubles, "initial": norm2(s.base) / 18, **ans["native"]}
        )
    return {**report, "native": rows}


def run(archive, ldc):
    g = enrollment(archive)
    calendar = Calendar(g, archive)
    m = Meter(g)
    data = twin.columns(ldc)
    old = json.loads((twin.HERE / "readings.json").read_bytes())
    old_components = {
        k: nx.number_connected_components(
            g.subgraph(
                v["centres"] + functools.reduce(operator.iadd, v["colour_pairs"], [])
            )
        )
        for k, v in old["preparations"].items()
    }
    require(min(old_components.values()) > 1, "Original aperture disconnected")
    choices = list(layouts(g))
    connected = [x for x in choices if linked(g, x) == 1]
    require(
        len(connected) == 537
        and connected[0] == HOST
        and SPLIT in choices
        and SPLIT not in connected,
        "Direct layouts",
    )
    bridges = sorted(nx.bridges(g))
    forest = nx.Graph(bridges)
    require(max(map(len, nx.connected_components(forest))) < 4, "Bridge obstruction")
    a = trial(g, m, data, calendar, HOST)
    b = trial(g, m, data, calendar, SPLIT)
    require(
        b["optimal_mean"]["joint"] < a["optimal_mean"]["joint"]
        and b["native"][0]["joint"] < a["native"][0]["joint"],
        "Cheaper detached comparison",
    )
    return {
        "release": old["release"],
        "level1_manifest_sha256": MANIFESTS["level1"],
        "sphere_sha256": calendar.digest,
        "wasm_sha256": data["wasm_sha256"],
        "reader_sha256": data["reader_sha256"],
        "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        "original_components": old_components,
        "direct_layouts": len(choices),
        "direct_connected": len(connected),
        "bridges": bridges,
        "face_rank": calendar.rank,
        "colour_words": 48,
        "collar_pairs": 4,
        "strict_even_odd_weights": ["1", "3/4", "1/4"],
        "strict_even_odd_common": "0",
        "probe_copy": "2/9",
        "route_copy": "1/3",
        "initial_assignment_copy": "1/3",
        "single_assignment": "1/3",
        "host": a,
        "detached": b,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, required=True)
    parser.add_argument("--ldc", type=Path)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    out = run(args.archive, args.ldc)
    payload = json.dumps(out, indent=2, default=str) + "\n"
    path = HERE / "readings.json"
    if args.write:
        path.write_text(payload)
    require(path.read_text() == payload, "Receipt changed")
    print(
        "Exact charges, layout bounds, two-step obstruction and Gaussian receiver verified."
    )


if __name__ == "__main__":
    main()
