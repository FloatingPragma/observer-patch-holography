"""Certify full-field work intervals for the frozen Level 202 material rays from local records."""

import argparse
from fractions import Fraction
from functools import lru_cache
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy import sparse
from scipy.sparse.linalg import spsolve

from ..fragment_threshold.check_native_rays import representation
from ..fragment_threshold import wide_paths
from ...row_02.charged_recoil_grating import closed_rims
from .complete_sphere import HERE, require

PRECISION = 10**6


class Aperture:
    def __init__(self, archive):
        require(
            sha256((archive / "manifest.json").read_bytes()).hexdigest()
            == closed_rims.MANIFEST,
            "Archive identity",
        )
        m = archive / "material"
        self.ids = np.memmap(m / "keys.u64", dtype="<u8", mode="r")
        self.nbr = np.memmap(m / "neighbors.u32", dtype="<u4", mode="r").reshape(-1, 3)
        self.rows = np.memmap(m / "rows.u8", dtype="u1", mode="r").reshape(-1, 48)
        self.enclosed = np.memmap(m / "core-mask.u8", dtype="u1", mode="r")
        self.back = np.memmap(m / "reverse.u8", dtype="u1", mode="r").reshape(-1, 3)
        self.electric = np.memmap(m / "electric.i8", dtype="i1", mode="r").reshape(
            -1, 8
        )

    @lru_cache(maxsize=None)
    def peers(self, owner):
        i = int(self.ids.searchsorted(np.uint64(owner)))
        require(
            i < len(self.ids) and self.ids[i] == owner and self.enclosed[i],
            "Owner or core",
        )
        result = []
        for s, j0 in enumerate(self.nbr[i]):
            j = int(j0)
            if not int(self.rows[i, 7]) & 1 << s:
                continue
            require(j < len(self.ids) and self.enclosed[j], "Archive margin reached")
            t = int(self.back[i, s])
            require(
                t < 3 and self.nbr[j, t] == i and self.back[j, t] == s,
                "Facing gateways",
            )
            if not int(self.rows[j, 7]) & 1 << t:
                continue
            left, right = int(self.electric[i, s]), int(self.electric[j, t])
            rank = int.from_bytes(
                self.rows[i, 8 + 2 * s : 10 + 2 * s].tobytes(), "little"
            )
            other = int.from_bytes(
                self.rows[j, 8 + 2 * t : 10 + 2 * t].tobytes(), "little"
            )
            require(
                left != -128 and left == -right and rank == other and rank > 0,
                "Facing observation",
            )
            result.append(int(self.ids[j]))
        return tuple(sorted(result))

    def graph(self, terminals, radius):
        seen = set(terminals)
        frontier = seen.copy()
        for _ in range(radius):
            frontier = {b for a in frontier for b in self.peers(a)} - seen
            seen.update(frontier)
        graph = nx.Graph()
        graph.add_nodes_from(sorted(seen))
        graph.add_edges_from((a, b) for a in seen for b in self.peers(a) if b in seen)
        return graph, {a: len(set(self.peers(a)) - seen) for a in seen}


def field_bounds(graph, exits, terminals):
    # Quantize *trial* potentials. Weak duality and an exactly repaired feasible
    # flow certify both sides of the bound independent of the floating solver.
    nodes = sorted(graph)
    index = {a: i for i, a in enumerate(nodes)}
    edges = sorted(tuple(sorted(e)) for e in graph.edges)
    n, k = len(nodes), len(terminals)
    incidence = np.zeros((n, len(edges)), dtype=np.int64)
    edge_index = {}
    for j, (a, b) in enumerate(edges):
        edge_index[a, b] = j
        incidence[index[a], j], incidence[index[b], j] = 1, -1
    D = sparse.csc_matrix(incidence)
    L = D @ D.T
    source = np.zeros((n, k), dtype=np.int64)
    for j, a in enumerate(terminals):
        source[index[a], j] += 1
        source[index[terminals[-1]], j] -= 1
    roots = source * PRECISION
    boundary = np.array([exits[a] for a in nodes], dtype=np.int64)
    require(np.any(boundary) and nx.is_connected(graph), "Boundary or connectivity")
    cut = spsolve(L[1:, 1:].tocsc(), source[1:, :])
    potential = np.vstack(
        (np.zeros(k), np.rint(PRECISION * cut).astype(np.int64))
    ).astype(np.int64)
    flow = D.T @ potential
    residual = roots - D @ flow
    for child, parent in reversed(
        list((b, a) for a, b in nx.bfs_edges(graph, nodes[0]))
    ):
        j = edge_index[tuple(sorted((child, parent)))]
        dif = residual[index[child]].copy()
        flow[j] += dif if child < parent else -dif
        residual[index[parent]] += dif
        residual[index[child]] = 0
    require(np.array_equal(D @ flow, roots), "Upper field divergence")
    wired = L + sparse.diags(boundary, dtype=np.int64)
    lower = np.rint(PRECISION * spsolve(wired.tocsc(), source)).astype(np.int64)
    boundary_flow = D.T @ lower

    # Python integers handle the Gram products and all subsequent work.
    def gram(a, b):
        return a.astype(object).T @ b.astype(object)

    upper = gram(flow, flow)
    dual = (
        gram(roots, lower)
        + gram(lower, roots)
        - gram(boundary_flow, boundary_flow)
        - gram(lower, boundary[:, None] * lower)
    )
    # A calibrated unit kick on one retained cycle gives nonzero circulation.
    circuit = nx.cycle_basis(graph)[0]
    return (
        dual,
        upper,
        {
            "owners": n,
            "seams": len(edges),
            "exits": int(boundary.sum()),
            "closed_cycle_for_unit_kick": circuit,
            "circulation_of_unit_cycle_kick": len(circuit),
        },
    )


def frozen(name, nweak, embedding, released):
    raw = gzip.decompress((wide_paths.HERE / f"{name}-ray.i64.gz").read_bytes())
    checksum = sha256(raw).hexdigest()
    require(
        checksum == released["sources"][name]["whole"]["12"]["trial_i64_sha256"],
        "Frozen ray changed",
    )
    vectors = np.frombuffer(raw, dtype="<i8").reshape(-1, 5).astype(object)
    gram = embedding.astype(object).T @ embedding.astype(object)
    weights = ((vectors @ gram) * vectors).sum(axis=1)
    require(np.all(weights >= 0), "Negative weight")
    rows = []
    pair_weights = {}
    for colours in combinations(range(12), 6):
        for lower in combinations(sorted(set(range(12)) - set(colours)), nweak):
            q = [int(i in colours) - 3 * int(i in lower) for i in range(12)]
            pair = lower if nweak == 2 else (*lower, 12)
            pair_weights[pair] = pair_weights.get(pair, 0) + int(weights[len(rows)])
            rows.append([*q, 0 if nweak == 2 else -3])
    q = np.array(rows, dtype=object)
    require(
        len(q) == len(weights) and np.all(q.sum(axis=1) == 0), "Source order or balance"
    )
    return q.T @ (q * weights[:, None]), sum(weights), checksum, pair_weights


def work(matrix, q):
    return Fraction(int(q @ matrix @ q), 18 * PRECISION**2)


def daughter_upper(matrix, charged):
    candidates = []
    for c in combinations(range(12), 3):
        for w in [12] if charged else sorted(set(range(12)) - set(c)):
            q = np.zeros(13, dtype=object)
            q[list(c)] = 1
            q[w] = -3
            candidates.append((work(matrix, q), list(c), w))
    val, c, w = min(candidates)
    return val, {
        "colour_slots": c,
        "lower_slot": w,
        "trial_upper": str(val),
        "placements": len(candidates),
    }


def decimal(value):
    return round(float(value), 10)


def pair_of_stars(graph, aperture, reference, charged, terminals):
    stars = {v: sorted(graph[v]) for v in sorted(graph) if graph.degree(v) == 3}
    far = nx.single_source_shortest_path_length(graph, terminals[0])
    for b in [reference] if charged else sorted(stars, key=far.get, reverse=True):
        if b not in stars:
            continue
        for a in sorted(stars, key=lambda x: (x not in terminals, x)):
            first = {a, *stars[a]}
            second = {b, *stars[b]}
            if any(x == y or y in aperture.peers(x) for x in first for y in second):
                continue
            # Potential -1 on the two centre owners and zero elsewhere has exactly
            # the stated six incoming/outgoing links and no loop circulation.
            return {
                "lower_owners": [a, b],
                "colour_owners": sorted(stars[a] + stars[b]),
                "work": "1/3",
                "closest_separation_lower_bound_hops": 2,
            }
    raise ValueError("No separated pair of complete three-arm stars")


def run(archive):
    record = json.loads((wide_paths.HERE / "wide-paths.json").read_bytes())
    paths = record["enrollment"]
    require(wide_paths.survey(archive) == paths, "Original guide changed")
    aperture = Aperture(archive)
    B = representation()
    rays = {
        n: frozen(n, weak, B, record) for n, weak in [("neutral", 2), ("charged", 1)]
    }
    observations = {}
    for name in ["target", "reference"]:
        path = paths[name]
        # Keep an external compensator adjacent to one endpoint. Check every full
        # three-arm candidate there; reverse the path to move it to the other endpoint.
        candidates = sorted(
            {
                b
                for a in [path[0], path[-1]]
                for b in aperture.peers(a)
                if b not in path and len(aperture.peers(b)) == 3
            }
        )
        require(candidates, "No accessible three-arm compensator")
        for spectator in candidates:
            terminals = [*path, spectator]
            panels = {}
            for radius in (2, 5):
                graph, exits = aperture.graph(terminals, radius)
                dual, upper, scope = field_bounds(graph, exits, terminals)
                readings = {}
                for mode, (moment, norm, checksum, pair_weights) in rays.items():
                    lo = Fraction(int((moment * dual).sum()), 18 * PRECISION**2 * norm)
                    hi = Fraction(int((moment * upper).sum()), 18 * PRECISION**2 * norm)
                    require(lo <= hi, "Invalid work enclosure")
                    first, first_arm = daughter_upper(upper, False)
                    second, second_arm = daughter_upper(upper, mode == "charged")
                    stars = pair_of_stars(
                        graph, aperture, spectator, mode == "charged", path
                    )
                    adjacent = Fraction(
                        sum(
                            w
                            for (a, b), w in pair_weights.items()
                            if terminals[b] in aperture.peers(terminals[a])
                        ),
                        norm,
                    )
                    require(adjacent > 0, "No adjacent negative branch")
                    readings[mode] = {
                        "adjacent_negative_probability": str(adjacent),
                        "independent_local_lower_work": str(
                            Fraction(1, 3) + adjacent / 6
                        ),
                        "frozen_ray_sha256": checksum,
                        "lower": str(lo),
                        "upper": str(hi),
                        "work_interval": [decimal(lo), decimal(hi)],
                        "independent_daughter_trial_uppers_on_path": [
                            first_arm,
                            second_arm,
                        ],
                        "frozen_minus_two_path_daughters_lower": decimal(
                            lo - first - second
                        ),
                        "separated_stars_on_same_graph": stars,
                        "frozen_minus_separated_stars_lower": decimal(
                            lo - Fraction(1, 3)
                        ),
                    }
                panels[str(radius)] = {"geometry": scope, "readings": readings}
            observations[f"{name} with reference {spectator}"] = {
                "path": path,
                "reference": spectator,
                "apertures": panels,
            }
    return {
        "release": "20261203-electric-seams-v1",
        "manifest_sha256": closed_rims.MANIFEST,
        "protocol_sha256": sha256((HERE / "PROTOCOL.md").read_bytes()).hexdigest(),
        "trial_potential_denominator": PRECISION,
        "measurements": observations,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument(
        "--archive", type=Path, required=True, help="Level 202 archive directory"
    )
    cli.add_argument("--write", action="store_true")
    args = cli.parse_args()
    data = run(args.archive)
    out = HERE / "frozen-aperture.json"
    if args.write:
        out.write_text(json.dumps(data, indent=2) + "\n")
    else:
        require(data == json.loads(out.read_bytes()), "Frozen aperture differs")
    for label, p in data["measurements"].items():
        print(
            label,
            {
                n: (v["work_interval"], v["frozen_minus_two_path_daughters_lower"])
                for n, v in p["apertures"]["5"]["readings"].items()
            },
        )
