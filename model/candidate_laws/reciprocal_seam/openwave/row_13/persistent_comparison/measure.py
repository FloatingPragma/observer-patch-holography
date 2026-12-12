"""Two fixed phase settings for released weak and whole-region comparisons."""

import argparse
import json
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations, product
from math import exp, isqrt
from pathlib import Path

import networkx as nx
import numpy as np
import sympy as sp

from ...row_12.three_regions.measure import MARKED, SOURCE, prepare
from ..weak_partner_binding.measure import (
    HOST,
    KAPPA,
    MANIFESTS,
    SPLIT,
    Calendar,
    Direct,
    H,
    Meter,
    Q,
    enrollment,
    gradient,
    require,
    twin,
)

HERE = Path(__file__).resolve().parent
MILLION = 10**6
NAMES = ("neutral", "positive", "unread")
ARMS = ("native", "gradient", "residual")


def micro(x):
    """Round a positive lower bound down."""
    return F((x * MILLION) // 1, MILLION)


def safe_exp(square, divisor, noise=F(0)):
    """Prove a rational lower bound on exp(-sqrt(square)/divisor)."""
    r = F(isqrt((square * MILLION**2) // 1) + 1, divisor * MILLION) if square else F(0)
    require((divisor * r) ** 2 >= square and 0 <= r < 128, "Upper exponent")
    if noise:
        u = F(isqrt((r * MILLION**2) // 1) + 1, MILLION)
        require(u * u >= r and (u + noise) ** 2 < 128, "Displacement bound")
        r = (u + noise) ** 2
    return micro((1 - r / 128) ** 128)


class Modes:
    def __init__(self, c):
        self.c = c
        C = sp.Matrix(c.C)
        a = sp.Matrix(list(c.area))
        A = sp.diag(*a)
        L = C.T * C
        require((9 * A - L).is_positive_semidefinite, "Area inequality")
        gap = L - A / 48 + a * a.T
        tri, piv = gap.LDLdecomposition(hermitian=False)
        require(
            tri * piv * tri.T == gap and all(x > 0 for x in piv.diagonal()),
            "Moving eigenvalues exceed 1/48",
        )
        require(
            4 * KAPPA * F(1, 8) == 9 and F(1, 48) * F(3, 4) == F(1, 8) ** 2,
            "Residual bound",
        )
        # Solve Lx=C^T d with the area-weighted constant removed.
        self.inverse = np.array((L + a * a.T).inv().tolist(), dtype=object)
        self.inverse = np.vectorize(F, otypes=[object])(self.inverse)
        factors = (
            (2 * sp.eye(len(a)) - A.inv() * L / 9).charpoly().as_poly().factor_list()[1]
        )
        require(
            len(factors) == 2 and all(m == 1 for _, m in factors), "Recurrence factors"
        )
        (constant, _), (moving, _) = sorted(factors, key=lambda x: x[0].degree())
        require(
            constant.degree() == 1
            and constant.eval(2) == 0
            and moving.degree() == 26
            and moving.LC() > 1
            and moving.content() == 1,
            "Nonintegral roots",
        )
        self.obstruction = {
            "fixed_root": 2,
            "moving_irreducible_degree": int(moving.degree()),
            "primitive_leading_coefficient": int(moving.LC()),
            "coefficients_sha256": sha256(
                str(moving.all_coeffs()).encode()
            ).hexdigest(),
        }
        k = c.C / np.sqrt(c.area.astype(float))
        vals, v = np.linalg.eigh(k.T @ k)
        self.lam = vals[1:]
        self.U = (k @ v[:, 1:]) / np.sqrt(self.lam)
        self.omega = np.sqrt(self.lam * (1 - self.lam / 36))
        self.theta = 2 * np.arcsin(np.sqrt(self.lam) / 6)
        require(np.max(abs(self.U.T @ self.U - np.eye(26))) < 1e-12, "Unit modes")

    def overlap(self, d):
        """Input is a native, signed, raw electric difference on the full sphere."""
        c = self.c
        x = self.inverse @ (c.C.T @ d)
        y = c.C @ x
        require(c.area @ x == 0 and np.array_equal(c.C.T @ y, c.C.T @ d), "Projection")
        p = F(y @ y)
        radius = F(x @ (c.area * x))
        # 1/omega² = 1/lambda + 1/(36-lambda), lambda <= 9.
        square = p * (radius + p / 27) / (KAPPA**2)
        raw, stationary = safe_exp(square, 1), safe_exp(square, 4)
        residual = safe_exp(square, 4, F(1, 30))
        require(0 < residual <= stationary, "Uniform noise margin")
        e = self.U.T @ d
        require(
            abs(e @ e - float(p)) < 1e-9
            and abs((e / self.lam) @ e - float(radius)) < 1e-9,
            "Exact transverse moments",
        )
        weights = e * e / (KAPPA * self.omega)
        exact1 = float(d @ c.damping @ d)
        require(
            abs(np.sum(weights * (1 - np.cos(self.theta))) / 2 - exact1) < 1e-12,
            "One-step damping",
        )
        # Independent exact recurrence, no translations during the wait.
        E, B = d.astype(object), np.zeros(len(c.area), dtype=object)
        probes = {}
        for n in range(9):
            if n in (0, 1, 3, 8):
                r = self.U.T @ (E - d).astype(float)
                b = (self.U.T @ c.C @ B.astype(float)) / np.sqrt(self.lam)
                q = r * r + b * b - float(H) * np.sqrt(self.lam) * b * r
                loss = np.sum(weights * (1 - np.cos(n * self.theta))) / 2
                require(
                    abs(np.sum(q / (4 * KAPPA * self.omega)) - loss) < 1e-11,
                    "Raw recurrence vs modes",
                )
                probes[n] = round(exp(-loss), 12)
            B = B - H * (c.C.T @ E) / c.area
            E = E + H * (c.C @ B)
        require(
            0 < raw <= exp(-sum(weights)) + 1e-10
            and 0 < stationary <= exp(-sum(weights) / 4) + 1e-10,
            "Visibility floor",
        )
        return {
            "transverse_squared": str(p),
            "inverse_moment": str(radius),
            "native_all_n_lower": str(raw),
            "native_samples": probes,
            "gradient_all_n_lower": str(stationary),
            "residual_all_n_lower": str(residual),
            "gradient_all_n": round(exp(-sum(weights) / 4), 12),
        }


def trial(station, modes, source, sites, full):
    """Use only selected outgoing labels, unnormalized pointer differences."""
    s = station
    probe = s.probe
    # Distinct fields can follow each sharp final word. We check this rather
    # than treating every word with the same aperture readings as identical.
    byword = {obs[0]: (obs, k) for obs, k in source.items()}
    require(len(byword) == len(source), "Single field per material word and collar")
    norm = twin.norm(source)
    require(
        sum(k * k for x, (_, k) in byword.items() if x[probe] == 4) * 2 == norm,
        "Probe weights",
    )
    observed = defaultdict(Counter)
    projected = {}
    for x, (obs, k) in byword.items():
        raw = tuple(Q[w] for w in x)
        if raw not in projected:
            E = s.base + np.array(obs[1], dtype=object)
            low = gradient(s.meter, s.edges, raw)
            require(
                np.all(modes.c.C.T @ low == 0)
                and np.array_equal(modes.c.D @ low, np.array(raw))
                and np.array_equal(modes.c.D @ E, np.array(raw)),
                "Same charged owners",
            )
            projected[raw] = (E, low)
        for a, b in combinations(sites, 2):
            left, right = sorted((x[a], x[b]))
            if not ((1 <= left <= 3 and 4 <= right <= 5) or (left, right) == (4, 5)):
                continue
            y = list(x)
            y[a], y[b] = x[b], x[a]
            if tuple(y) not in byword:
                continue
            dest, j = byword[tuple(y)]
            if not observed[a, b][abs(Q[left] - Q[right]), "unread"]:
                require(
                    s.swap(obs, s.path(a, b)) == dest, "Native exchange and field lift"
                )
            charge = abs(Q[left] - Q[right])
            observed[a, b][charge, "unread"] += abs(j * k)
            if probe not in (a, b):
                observed[a, b][charge, NAMES[x[probe] - 4]] += abs(j * k)
    results = []
    recovered = {name: nx.Graph() for name in NAMES}
    for graph in recovered.values():
        graph.add_nodes_from(sites)
    floor = defaultdict(list)
    weak = defaultdict(list)
    for a, b in combinations(sites, 2):
        data = observed[a, b]
        if not data:
            continue
        path = s.path(a, b)
        r = s.current(path)
        bycharge = {
            charge: modes.overlap(r * charge) for charge in sorted({i for i, _ in data})
        }
        rates = {}
        for name in NAMES:
            if name != "unread" and probe in (a, b):
                continue
            scale = norm if name == "unread" else norm // 2
            coeff = {z: F(data[z, name], scale) for z in bycharge}
            colour = sum((coeff.get(i, F(0)) for i in [1, 4]), F(0))
            if colour:
                recovered[name].add_edge(a, b)
            row = {"weights": {z: str(v) for z, v in coeff.items()}}
            for arm in ARMS:
                minimum = {z: F(v[arm + "_all_n_lower"]) for z, v in bycharge.items()}
                total = sum((coeff[z] * minimum[z] for z in coeff if z != 3), F(0))
                if total:
                    require(colour == F(2, 3), "One weak per detected region")
                    floor[name, arm].append(total)
                    row[arm + "_coloured_lower"] = str(micro(total))
                    if arm == "gradient":
                        row["gradient_coloured"] = round(
                            sum(
                                float(coeff[z]) * v["gradient_all_n"]
                                for z, v in bycharge.items()
                                if z != 3
                            ),
                            12,
                        )
                if 3 in coeff:
                    total = coeff[3] * minimum[3]
                    weak[name, arm].append(total)
                    row[arm + "_weak_lower"] = str(micro(total))
            rates[name] = row
        results.append({"pair": [a, b], "overlap": bycharge, "rates": rates})
    groups = {
        name: sorted(sorted(g) for g in nx.connected_components(graph))
        for name, graph in recovered.items()
    }
    if full:
        expected = sorted([sorted(t) for t in SOURCE] + [[probe]])
        require(
            all(g == expected for g in groups.values()), "Blind recovery in all sectors"
        )
        require(
            all(graph.number_of_edges() == 9 for graph in recovered.values()),
            "Exactly nine colour-weak pairs",
        )
    else:
        require(
            all(not graph.number_of_edges() for graph in recovered.values()),
            "No colour placement arm",
        )
    for name in NAMES:
        for arm in ARMS:
            expected = 36 if name == "unread" else 27
            if not full:
                expected = 6 if name == "unread" else 3
            require(
                len(weak[name, arm]) == expected and min(weak[name, arm]) > 0,
                "Weak comparisons",
            )
    witnesses = {}
    for name in NAMES[:2]:
        for arm in ARMS:
            all_edges = sum(weak[name, arm])
            visibility = {
                tuple(sorted(y["pair"])): F(y["overlap"][3][arm + "_all_n_lower"])
                for y in results
                if 3 in y["overlap"]
            }
            # Direct check of each placement and each internal pair, computed
            # independently from the 4:1:1 minority statistics.
            selected = list(product(*SOURCE)) if full else [sites[:3]]
            values = []
            for a, b, c in selected:
                terms = [
                    F(j, 3) * visibility[tuple(sorted(e))]
                    for j, e in [(2, (a, b)), (2, (a, c)), (1, (b, c))]
                ]
                values.append(sum(terms))
            require(
                sum(values) == len(values) * all_edges and all_edges > 1,
                "Three-partner witness",
            )
            if arm != "native":
                require(min(values) > 1, "Every stationary or residual placement")
            witnesses[name + "_" + arm] = {
                "summed_lower": str(micro(all_edges)),
                "least_placement_lower": str(micro(min(values))),
                "placement_count_above_one": sum(1 for val in values if val > 1),
            }
    return {
        "three_partner": witnesses,
        "field_classes": len(projected),
        "words": len(source),
        "groups": groups,
        "weak_lower": {
            k + "_" + arm: str(micro(min(v))) for (k, arm), v in weak.items()
        },
        "colour_weak_lower": {
            k + "_" + arm: str(micro(min(v))) for (k, arm), v in floor.items()
        },
        "pairs": results,
    }


def run(archive, ldc):
    g = enrollment(archive)
    c = Calendar(g, archive)
    meter = Meter(g)
    data = twin.columns(ldc)
    modes = Modes(c)
    obj = {
        "release": "20261203-electric-seams-v1",
        "level1_manifest_sha256": MANIFESTS["level1"],
        "sphere_sha256": c.digest,
        "wasm_sha256": data["wasm_sha256"],
        "reader_sha256": data["reader_sha256"],
        "design_sha256": sha256((HERE / "DESIGN.md").read_bytes()).hexdigest(),
        "recurrence": modes.obstruction,
    }
    for label, sites in [("host", HOST), ("detached", SPLIT)]:
        s = Direct(g, meter, data, sites, (sites[0], sites[2]))
        even, _ = s.filters(s.direct(next(iter(twin.words()))))
        collar = next(iter(even))[2]
        src = Counter({obs: k for obs, k in even.items() if obs[2] == collar})
        obj[label] = trial(s, modes, src, sites, False)
        if label == "host":
            obj["full"] = trial(s, modes, prepare(s), MARKED, True)
    return obj


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive", required=True, type=Path)
    p.add_argument("--ldc", type=Path)
    p.add_argument("--write", action="store_true")
    args = p.parse_args()
    obj = run(args.archive, args.ldc)
    text = json.dumps(obj, indent=2) + "\n"
    path = HERE / "readings.json"
    if args.write:
        path.write_text(text)
    require(path.read_text() == text, "Changed output")
    for name in ("host", "detached", "full"):
        print(name, obj[name]["weak_lower"], obj[name]["colour_weak_lower"])
