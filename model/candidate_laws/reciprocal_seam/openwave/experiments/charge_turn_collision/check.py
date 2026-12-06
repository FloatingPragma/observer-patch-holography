"""Independent checks of three playable comparisons on the pinned radius-3000 face cut."""
import argparse
from collections import Counter, defaultdict
from fractions import Fraction as F
from hashlib import sha256
import json
from pathlib import Path

import networkx as nx
import numpy as np
from scipy.sparse.linalg import spsolve

from model.candidate_laws.reciprocal_seam.electric import CHARGE_THIRDS, repair_terms, swap_term

HERE = Path(__file__).resolve().parent
RELEASE = "20261203-electric-seams-v1"
MANIFEST = "4c394867bb29e6f11a783817708eb7e04e65405d9b2185c72eda04bb01a3bb47"
CAMERA = "b2d6d94ff0977a06fd3d8d98edcb7b556595cbf7df7ab94b8fb0419928173de4"
FACE = (1597173416, 1597173419, 1597173417, 1597173462, 1597173463, 1597173460)
FIRST, DONOR = FACE[3:5]
SECOND = 1597173426


def verified(path, digest):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"Input digest differs at {path}")
    return json.loads(raw)


def rim_edges(ring):
    return list(zip(ring, (*ring[1:], ring[0])))


def source_graphs(packet):
    rows = {r[0]: r for r in packet["nodes"]}
    geometry, enrolled = nx.Graph(), nx.Graph()
    for home, row in rows.items():
        for slot, peer in enumerate(row[4]):
            if peer is None:
                continue
            geometry.add_edge(home, peer)
            if row[6][slot] >> 4 != 3:
                enrolled.add_edge(home, peer)
    return rows, geometry, enrolled


def check_birth(rows, home):
    row = rows[home]
    slot, = [i for i, w in enumerate(row[6]) if w >> 4 == 1]
    peer, back = row[4][slot], row[5][slot]
    assert rows[peer][4][back] == home and row[7][slot] == rows[peer][7][back]
    assert row[8][slot] == -rows[peer][8][back]
    assert row[8][6] == -3 and rows[peer][8][6] == 0
    assert any(w >> 4 == 0 and w & 3 == 1 and rank > row[7][slot]
               for w, rank in zip(row[6], row[7]))
    return {"charged": home, "partner": peer, "rank": row[7][slot]}


def material(left, right):
    load = (0, 1, 1, 1, 1, 1, 2)
    swap = swap_term(left, right)
    overlap = int(swap.amplitude.real) if (swap.left, swap.right, swap.flux) == (left, right, 0) else 0
    return 8 * (load[left] - load[right]) ** 2 + F(1-overlap, 2)


def pair_meters(graph):
    depths = nx.single_source_shortest_path_length(graph, FIRST, cutoff=18)
    ball = graph.subgraph(depths)
    nodes = sorted(ball)
    idx = {u: i for i, u in enumerate(nodes)}
    free = [idx[u] for u in nodes if depths[u] < 18]
    lap = nx.laplacian_matrix(ball, nodelist=nodes).tocsc()
    def measure(homes):
        q = np.zeros(len(nodes))
        for u in homes:
            q[idx[u]] = CHARGE_THIRDS[5]
        phi = np.zeros(len(nodes))
        phi[free] = spsolve(lap[free, :][:, free], q[free])
        assert max(abs((lap @ phi - q)[free])) < 1e-10
        # Independent potential-charge evaluation of the electric energy.
        field = np.dot(q, phi)/18
        stock = {u: 5 for u in homes}
        matter = sum(material(stock.get(u, 0), stock.get(v, 0)) for u, v in ball.edges)
        return float(matter), float(field)
    m, e = zip(*(measure(s) for s in ((), (FIRST,), (SECOND,), (FIRST, SECOND), (FIRST, DONOR))))
    assert depths[SECOND] == 10 and m == (0, 25.5, 25.5, 51, 34)
    assert nx.has_path(ball.subgraph(u for u in nodes if depths[u] < 18), FIRST, SECOND)
    assert e[3] > e[1] + e[2] and abs(e[3]-e[1]-e[2]-.296293637) < 1e-8
    return {"gateway_distance": depths[SECOND], "material_blank_first_second_pair_adjacent": m,
            "electric_blank_first_second_pair_adjacent": [round(v, 9) for v in e],
            "anchored_second_and_pair_keV": [round(511*e[i]/e[1], 3) for i in (2, 3)]}


def face_boundaries(native, enrolled):
    # Find six-cycles in the full observed wiring. Unenrolled edges join adjacent
    # hexagons. Count boundary edges modulo two, then order each closed circuit.
    rings = [r for r in nx.simple_cycles(native, length_bound=6) if len(r) == 6]
    incident = defaultdict(list)
    for i, ring in enumerate(rings):
        for a,b in rim_edges(ring):
            incident[tuple(sorted((a,b)))].append(i)
    dual = nx.Graph()
    dual.add_nodes_from(range(len(rings)))
    exposed = set()
    for edge, tiles in incident.items():
        if not enrolled.has_edge(*edge):
            if len(tiles) == 1:
                exposed.update(tiles)
            else:
                assert len(tiles) == 2
                dual.add_edge(*tiles)
    faces = []
    for group in nx.connected_components(dual):
        if group & exposed:
            continue
        counts = Counter(tuple(sorted(edge)) for i in group for edge in rim_edges(rings[i]))
        border = nx.Graph(edge for edge, n in counts.items() if n % 2)
        if border.number_of_edges():
            assert nx.is_connected(border) and all(d == 2 for _, d in border.degree)
            faces.append(nx.find_cycle(border))
    return faces


def turns(graph, geometry):
    dist = nx.single_source_shortest_path_length(graph, DONOR, cutoff=16)
    ball = graph.subgraph(dist)
    faces = face_boundaries(geometry.subgraph(dist), ball)
    electric = {tuple(sorted(e)): F(0) for e in ball.edges}
    def read(a, b):
        return electric[tuple(sorted((a,b)))] * (1 if a < b else -1)
    def add(a, b, flux):
        electric[tuple(sorted((a,b)))] += flux * (1 if a < b else -1)
    term = next(t for t in repair_terms(6,0) if t.left == 4)
    add(DONOR, FIRST, term.flux)
    magnetic = [F(0)] * len(faces)
    traces = []
    for step in range(7):
        ys = [read(*e) for e in rim_edges(FACE)]
        traces.append(str(max(abs(a-b) for a,b in zip(ys[:3], ys[3:]))))
        if step == 6:
            break
        for i, ring in enumerate(faces):
            magnetic[i] -= sum(read(*edge) for edge in ring)/3
        for ring, b in zip(faces, magnetic):
            for a,v in ring:
                add(a,v,b/3)
    assert all(F(x) > 1 for x in traces)
    shells = [Counter(nx.single_source_shortest_path_length(graph, u, cutoff=6).values()) for u in FACE]
    assert any(shells[i] != shells[i+3] for i in range(3))
    remote = min(u for u in ball if dist[u] == 10 and ball.degree[u] == 3)
    controls = {}
    for label, other in (("polar", remote), ("axis", FACE[3])):
        marks = (FACE[0], other)
        def control(a, b):
            return int(b in marks) - int(a in marks)
        charges = [sum(control(u,v) for v in ball[u]) for u in ball]
        assert sorted(q for q in charges if q) == [-3,-3,1,1,1,1,1,1]
        assert all(sum(control(*e) for e in ring) == 0 for ring in faces)
        profile = [control(*e) for e in rim_edges(FACE)]
        controls[label] = {"stationary_profile": profile, "opposite_mismatch":
                           max(abs(a-b) for a,b in zip(profile[:3], profile[3:]))}
    return {"opposed_signed_mismatch_thirds": traces, "chart_faces": len(faces),
            "opposed_shell_counts_differ": True, "controls": controls, "remote_control": remote}


def collision():
    # Solve the balanced six-cycle independently using its linear constraints:
    # the donor's two ring edges bear net -2 thirds, the extra lead supplies -1.
    # The prepared red on rim slot 0 and blue on slot 5 each supply +1.
    supply = [1, 0, 0, 0, -2, 1]
    sums = np.cumsum(supply)
    edge = [F(int(x))-F(int(sum(sums)),6) for x in sums]
    assert sum(edge) == 0
    result, all_branches, materials, opening = [], {}, {}, {}
    for k in (-1,0,1,-5,5):
        flux = -edge[3] + 3*k
        assert flux == 3*k - F(1,2)
        opening[k] = sum((f-3*k)**2 for f in edge)/18  # off-ring terms are fixed
        outcomes = {}
        materials[k] = Counter()
        for t in repair_terms(6,0,flux):
            delta = (t.flux**2-flux**2)/18
            loss = material(6,0)-material(t.left,t.right)
            probability = F(abs(t.amplitude)**2)
            materials[k][(t.left,t.right,t.collar)] += probability
            p = outcomes.setdefault(str(t.left), {"field_change": str(delta), "contact_loss": str(loss), "probability": 0})
            assert p["field_change"] == str(delta) and p["contact_loss"] == str(loss) == "32"
            p["probability"] += probability
        assert len(materials[k]) == 4 and sum(materials[k].values()) == 1
        assert all(q["probability"] == F(1,2) for q in outcomes.values())
        all_branches[k] = sum(q["probability"] * F(q["field_change"]) for q in outcomes.values())
        for q in outcomes.values():
            q["probability"] = str(q["probability"])
        if abs(k) <= 1:
            result.append(outcomes)
    assert [r["4"]["field_change"] for r in result] == ["-2/3","1/3","4/3"]
    assert all(all_branches[k] == F(1,6) + F(k,2) for k in all_branches)
    assert opening[-5] == opening[5] and all(m == materials[0] for m in materials.values())
    separation = all_branches[5] - all_branches[-5]
    assert separation == 5 and separation > 4
    return {"inner_trials": result, "mean_field_changes_including_all_branches":
            {str(k): str(v) for k,v in all_branches.items()}, "required_store_span_at_five": str(separation)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="Original level202-r3000 acquisition folder")
    parser.add_argument("camera", type=Path, help="Collider docs/LSS/data/player-electric/face.json")
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    run = verified(args.archive/"manifest.json", MANIFEST)
    packet = verified(args.camera, CAMERA)
    assert run["release"] == packet["release"] == RELEASE and run["run"] == packet["run"] == "level202-r3000"
    rows, geometry, graph = source_graphs(packet)
    report = {"release": RELEASE, "manifest_sha256": MANIFEST, "camera_sha256": CAMERA,
              "births": [check_birth(rows, u) for u in (FIRST, SECOND)], "pair": pair_meters(graph),
              "turn": turns(graph, geometry), "collision": collision()}
    encoded = json.dumps(report, indent=2, sort_keys=True) + "\n"
    if args.verify:
        if encoded != (HERE/"result.json").read_text():
            raise ValueError("The three observer comparisons differ from the stored result")
        print("Verified the pair meters, seven exact directional readings and all twenty collision branches.")
    else:
        print(encoded, end="")


if __name__ == "__main__":
    main()
