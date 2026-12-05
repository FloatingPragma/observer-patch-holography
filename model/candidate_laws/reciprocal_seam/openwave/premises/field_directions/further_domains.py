"""The same readout on two further domains (first method).

From the RER root:

    python3 -B model/candidate_laws/reciprocal_seam/openwave/premises/field_directions/further_domains.py

(1) The complete Level 1 sphere with all 120 gateways opened, a declared preparation of this test (every
    owner then has three gateways on cycles). Complete launch space, face circulations and unit B_0
    through the closure of the registered face step.
(2) The registered Level 2 sphere of the same seed. Complete launch space at step zero (every later field
    of a source-free launch is divergence-free, so the space is invariant under the step) and the face
    circulations through the closure bound rank(C) - 1.
Uses the functions of port_rank.py. Writes further-domains.json beside this file.
"""
import json
import os
import sys
from collections import Counter
from hashlib import sha256
from pathlib import Path

ROOT = Path(os.environ.get("RER_ROOT") or Path(__file__).resolve().parents[6])
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(Path(__file__).resolve().parent))

import numpy as np  # noqa: E402

import port_rank as pr  # noqa: E402
from model.candidate_laws.reciprocal_seam.engine import native_inputs  # noqa: E402
from model.candidate_laws.reciprocal_seam.openwave.row_29 import finite_pulse as fp  # noqa: E402

HERE = Path(__file__).resolve().parent
OUT = HERE / "further-domains.json"


def load(level):
    register = json.loads((fp.RUNS / "manifest.json").read_text())["runs"]
    run = next(r for r in register if r["level"] == level and r["seed"] == pr.SEED)
    path = fp.RUNS / run["archive"]
    assert sha256(path.read_bytes()).hexdigest() == run["archive_sha256"]
    with np.load(path, allow_pickle=False) as archive:
        graph, reverse, rows, mouths = (archive[k] for k in ("neighbors", "reverse", "primary_rows", "mouths"))
    ports, _ = native_inputs(graph, reverse, rows)
    g = {a: tuple(zip(map(int, row), map(int, reverse[a]), strict=True)) for a, row in enumerate(graph)}
    return run, dict(enumerate(ports)), g, mouths.astype(int).tolist()


def study(nodes, edges, faces, ports, cells, steps, *, full_space, magnetic, closure):
    launches, info = pr.build_launches(nodes, edges, faces, steps=steps, full_space=full_space, magnetic=magnetic,
                                       closure=closure)
    assert info.get("loop_closure_step_max", info.get("loop_closure_step_bound")) < steps, "run shorter than closure"
    census, per_receiver = pr.rank_analysis(launches, faces, ports, cells, nodes)
    three = [r for r in nodes if len(ports[r]) == 3]
    return {**info, "launches": len(launches),
            "owners_by_enrolled_gateways": dict(sorted(Counter(len(ports[a]) for a in nodes).items())),
            "owners_by_mouth_class": {str(k): v for k, v in sorted(Counter(cells[a].kind for a in nodes).items())},
            "rank_census": census,
            "owners_with_normal_rank_zero_in_every_family": sum(
                1 for a in nodes if all(per_receiver[a][k]["normal"] == 0 for k in pr.FAMILIES)),
            "first_readings": pr.first_readings(launches, ports, three)}, per_receiver


def main():
    G, Y = pr.port_geometry()
    dist = pr.port_distances()
    manifest = fp.RUNS / "manifest.json"
    out = {"release": pr.RELEASE, "seed": pr.SEED,
           "inputs_sha256": {"runs/manifest.json": sha256(manifest.read_bytes()).hexdigest()}}

    run, ports, g, mouths = load(1)
    out["inputs_sha256"]["runs/" + run["archive"]] = run["archive_sha256"]
    nodes = sorted(ports)
    all_ports = {a: [(s, peer) for s, (peer, _) in enumerate(g[a])] for a in nodes}
    edges = tuple(sorted({pr.edge(a, b) for a, links in all_ports.items() for _, b in links}))
    faces = fp.enrolled_faces(g, set(edges))
    cells = {a: pr.Cell(mouths[a], G, Y, dist) for a in nodes}
    opened, per_receiver = study(nodes, edges, faces, all_ports, cells, 46, full_space=True, magnetic=True,
                                 closure=True)
    opened["owners_whose_step_zero_ranks_equal_their_ranks_through_closure"] = sum(
        1 for a in nodes if per_receiver[a]["all_t0"] == per_receiver[a]["all"])
    out["level_1_all_gateways_opened"] = opened

    run, ports, g, mouths = load(2)
    out["inputs_sha256"]["runs/" + run["archive"]] = run["archive_sha256"]
    nodes = sorted(ports)
    edges = tuple(sorted({pr.edge(a, b) for a, links in ports.items() for _, b in links}))
    faces = fp.enrolled_faces(g, set(edges))
    cells = {a: pr.Cell(mouths[a], G, Y, dist) for a in nodes}
    level2, _ = study(nodes, edges, faces, ports, cells, len(faces) + 4, full_space=False, magnetic=False,
                      closure=False)
    cycles, components = pr.cycle_basis(nodes, edges)
    tally = Counter()
    for r in nodes:
        rows = []
        for flux in cycles:
            w = [pr.F0] * 3
            for slot, peer in ports[r]:
                value = flux.get(pr.edge(r, peer), 0)
                w[slot] = pr.F1 * (value if r < peer else -value)
            if any(w):
                rows.append(w)
        basis = pr.echelon(rows, 3)
        images = [cells[r].components(w) for w in basis]
        tally[len(ports[r]), pr.rank_of([v for v, _ in images], 3), pr.rank_of([[c[0]] for _, c in images], 1),
              pr.rank_of([[c[1], c[2]] for _, c in images], 2), len(basis),
              pr.rank_of([[sum(w)] for w in basis], 1)] += 1
    level2["complete_launch_space_step_zero"] = {
        "divergence_free_dimension": len(cycles), "components": components,
        "rank_census": [dict(zip(("enrolled_gateways",) + pr.RANKS, k), receivers=n) for k, n in sorted(tally.items())],
        "owners_with_normal_rank_zero": sum(n for k, n in tally.items() if k[2] == 0)}
    out["level_2_registered"] = level2

    pr.write_json(OUT, out)
    for key in ("level_1_all_gateways_opened", "level_2_registered"):
        part = out[key]
        print(key, {k: v for k, v in part.items() if k not in ("rank_census", "complete_launch_space_step_zero")})
        for kind, table in part["rank_census"].items():
            print(" ranks", kind)
            for row in table:
                print("    ", row)
        if "complete_launch_space_step_zero" in part:
            print(" complete launch space at step zero", part["complete_launch_space_step_zero"])


if __name__ == "__main__":
    main()
