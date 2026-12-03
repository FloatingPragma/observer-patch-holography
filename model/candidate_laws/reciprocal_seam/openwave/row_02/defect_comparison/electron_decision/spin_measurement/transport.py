"""Transmit one charge-preserving orbital qubit between two native Level 202 observers."""

import argparse
from hashlib import sha256
import json
from math import exp, factorial, log, sqrt
from pathlib import Path

if not __package__:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[8]))
from model.candidate_laws.reciprocal_seam_history.inputs import archive_data, science_module
import sys

import numpy as np
import networkx as nx
import sympy as sp
from scipy.sparse import coo_matrix, csgraph
from scipy.sparse.linalg import expm_multiply

HERE = Path(__file__).resolve().parent
RESEARCH = next(p for p in HERE.parents if (p / "Lean/Geometry").is_dir())
sys.path.insert(0, str(RESEARCH))
from model.candidate_laws.reciprocal_seam.openwave.row_02.compact_lepton_tag import compile_rotation, enact
from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from model.experiments.joined_seam.replay import DOUBLE, VACANT, WEAK_UP, WEAK_DOWN, charged_write

TAG = 4293383343
RELEASES = 32768
SEED = 2026120243


def guide_check(case, internal, routes):
    """Exact rank of the joint energy and oriented-current channels on the recorded cycles."""
    declared = {tuple(sorted(edge)) for edge in internal}
    cells = [c["offset"] for c in case["cells"]]
    external = {frozenset(((cells[a], p), (cells[b], q))) for a, p, b, q in case["gateways"]}
    shared = None
    rows = []
    k = sp.Symbol("k")
    for route in routes:
        points = [(s["station"], s["port"]) for s in route["sites"]]
        n = len(points)
        assert len(set(points)) == route["length"] == n
        gateways = []
        for a, b in zip(points, points[1:] + points[:1]):
            if a[0] == b[0]:
                assert tuple(sorted((a[1], b[1]))) in declared
            else:
                assert frozenset((a, b)) in external
                gateways.append([list(a), list(b)])
        if shared is None:
            shared = gateways
        assert gateways == shared and len(shared) == 6
        shift = sp.eye(n)[list(range(1, n))+[0], :]
        energy = sp.eye(n) - (shift + shift.T)/2
        current = (shift - shift.T)/(2*sp.I)
        assert sp.eye(n) - energy + sp.I*current == shift
        polynomial = shift.charpoly(k).as_poly()
        assert polynomial.as_expr() == k**n-1 and sp.gcd(polynomial, polynomial.diff()).degree() == 0
        rows.append({"ports": n, "energy_only_two_dimensional_channels": (n-2)//2,
                     "directed_energy_current_channels": n, "joint_channel_dimension": 1})
    return {"shared_interobserver_gateways": shared, "cycles": rows}


def independent_flight(h, launch, dwell):
    """Short Taylor steps provide an independent propagator and an exact-arithmetic error bound."""
    steps, degree = 16, 22
    z = -1j*dwell/steps
    result = launch.copy()
    for _ in range(steps):
        term = result.copy()
        aggregate = term.copy()
        for m in range(1, degree+1):
            term = (z/m) * (h @ term)
            aggregate += term
        result = aggregate
    # Gershgorin bounds the full Hermitian H by the maximum degree.
    radius = 2*max(h.diagonal())*abs(z)
    local_tail = exp(radius)*radius**(degree+1)/factorial(degree+1)
    total_tail = steps*local_tail*(1+local_tail)**(steps-1)
    return result, total_tail


def collect(columns, path):
    """Compile one common, charge-preserving decoder for the two supplied columns."""
    assert np.allclose(columns.conj().T @ columns, np.eye(2))
    matrix = np.eye(12, dtype=complex)
    # QR elimination in native path order. Each rotation is an isolated
    # equal-load exchange, with dwell and local phase compensation.
    for k in range(2):
        for j in range(11, k, -1):
            a, b = path[j-1], path[j]
            values = (matrix[[a, b]] @ columns)[:, k]
            lengths = abs(values)
            if np.linalg.norm(lengths) < 1e-14:
                continue
            angle = np.arctan2(lengths[1], lengths[0])
            c, s = np.cos(angle), np.sin(angle)
            exchange = np.exp(-1j*angle)*np.array([[c, 1j*s], [1j*s, c]])
            left = np.exp(1j*angle)*np.diag([1, 1j])
            right = np.diag([1, -1j])*np.exp(-1j*np.angle(values))
            matrix[[a, b]] = left @ exchange @ right @ matrix[[a, b]]
    points = np.eye(12, dtype=complex)[:, path[:2]]
    np.testing.assert_allclose(matrix @ columns, points, atol=5e-12)
    np.testing.assert_allclose(matrix @ matrix.conj().T, np.eye(12), atol=2e-12)
    return matrix


def axis_columns():
    return {"Z": np.eye(2, dtype=complex),
            "X": np.array([[1, 1], [1, -1]])/sqrt(2),
            "Y": np.array([[1, 1], [1j, -1j]])/sqrt(2)}


def tomography(source_code, receiver_code, flight, src_path, rec_path, herald, rng):
    """Prepare six states with one source encoder, read X/Y/Z at the destination."""
    basis = np.eye(12, dtype=complex)
    src_points = basis[:, src_path[:2]]
    rec_points = basis[:, rec_path[:2]]
    encoder = collect(source_code, src_path).conj().T
    decoder = collect(receiver_code, rec_path)
    free_output = flight @ encoder @ src_points
    accepted = rec_points.conj().T @ decoder @ free_output
    joint_success = abs(accepted[0, 0])**2
    np.testing.assert_allclose(accepted, np.eye(2)*sqrt(joint_success), atol=3e-12)
    checks = []
    for source_axis, initial in axis_columns().items():
        for sign in (0, 1):
            # A source split/phase prepares the named orientation from the
            # heralded port. Common encoding and free evolution then follow.
            oriented = collect(src_points @ initial, src_path).conj().T @ src_points[:, sign]
            out = decoder @ flight @ encoder @ oriented
            received = np.vdot(out, out).real
            for read_axis, analyzer in axis_columns().items():
                after = collect(rec_points @ analyzer, rec_path) @ out
                yes, no = abs(after[rec_path[:2]])**2
                probs = np.array([yes, no, received-yes-no, 1-received])
                assert probs.min() > -2e-13
                probs = np.maximum(probs, 0); probs /= probs.sum()
                basis_yes = abs(analyzer[:, 0].conj() @ initial[:, sign])**2
                assert abs(yes/(yes+no)-basis_yes) < 2e-12
                issued = RELEASES
                lower = int(rng.binomial(issued, herald))
                pos, neg, outside_code, missed = map(int, rng.multinomial(lower, probs))
                n = pos+neg
                # Conditional on n, union-bound the 36 settings from two
                # codebooks. Record rather than presuppose the sampled counts.
                width = sqrt(log(2*36/.01)/(2*n))
                assert abs(pos/n-basis_yes) <= width
                checks.append(dict(launch=source_axis+("+" if sign==0 else "-"), analyzer=read_axis,
                                   strict_birth_replicas=issued, upper_partner_herald=lower,
                                   other_partner_outcome=issued-lower, no_receiver_arrival=missed,
                                   receiver_outside_accepted_code=outside_code, positive=pos, negative=neg,
                                   exact_plus_given_accept=round(basis_yes, 9)))
    return {"conditional_acceptance_after_original_herald": round(joint_success, 10),
            "acceptance_per_original_strict_birth": round(herald*joint_success, 10),
            "pointer_banks": checks}


def coordinate_turn(code, mouths, internal, p_herald, p_arrival, rng):
    """Compare a native 120-degree port rotation with idle on the arrived tag."""
    mesh = nx.Graph(internal)
    rotations = [p for p in nx.algorithms.isomorphism.GraphMatcher(mesh, mesh).isomorphisms_iter()
                 if all(p[m] == mouths[(i+1) % 3] for i, m in enumerate(mouths))]
    assert len(rotations) == 1
    perm = [rotations[0][i] for i in range(12)]
    frame = np.array(oriented_cell_frames()[0], dtype=float)
    rotation = frame[:, perm] @ np.linalg.pinv(frame)
    np.testing.assert_allclose(rotation @ frame, frame[:, perm], atol=1e-12)
    np.testing.assert_allclose([np.linalg.det(rotation), np.trace(rotation)], [1, 0], atol=1e-12)
    word = compile_rotation(mesh, perm, 0)
    panels = []
    for k in (1, 2, 3):
        route = enact(12, word*k, mesh)
        turn = np.eye(12, dtype=complex)[:, route]
        if k == 3:
            assert route == list(range(12))
        compressed = code.conj().T @ turn @ code
        survival = np.linalg.svd(compressed, compute_uv=False)**2
        for label, axis in axis_columns().items():
            for j in (0, 1):
                original = code @ axis[:, j]
                rotated = turn @ original
                re = np.vdot(original, rotated).real
                # Separate enrollments for port-rotation vs idle interference
                # and for a post-rotation receiver code projection.
                p_keep = np.linalg.norm(code.conj().T @ rotated)**2
                p_bright = (1+re)/2
                meters = {}
                for reader, p in (("inside_code", p_keep), ("bright_vs_idle", p_bright)):
                    lower = int(rng.binomial(RELEASES, p_herald))
                    caught = int(rng.binomial(lower, p_arrival))
                    yes = int(rng.binomial(caught, np.clip(p, 0, 1)))
                    meters[reader] = {"strict_birth_replicas": RELEASES, "upper_partner_herald": lower,
                                      "whole_cell_arrivals": caught, "yes": yes, "no": caught-yes,
                                      "exact_probability_given_arrival": round(float(p), 9)}
                panels.append({"turn_degrees": 120*k, "encoding": label+("+" if j==0 else "-"),
                               "min_max_code_survival_over_all_qubit_states":
                                   np.round(np.sort(survival), 9).tolist(), "meters": meters})
    return {"physical_port_permutation": perm, "native_swaps_per_third_turn": word,
            "scope": "Whole-stock receiver spatial-coordinate permutation. The coherent controlled word and the unchanged reference define the phase comparison.",
            "panels": panels}


def run():
    _cycle = science_module("birth_vacancy_route")._cycle
    graph = science_module("birth_exchange_audit").graph
    inputs = {name: (archive_data() /name).read_bytes() for name in ("compact-cells.json", "colour-routes.json")}
    hashes = {name: sha256(raw).hexdigest() for name, raw in inputs.items()}
    assert hashes == {"compact-cells.json": "5b2dd1d617b3b8d2d4d9a3ac8e63960f9452390faf55b7cd200ec60a483b3413",
                      "colour-routes.json": "27e0be495d0a889398fd740d5c5cf228dbf723b18070ceda8d9701b7f765b0e4"}
    geometry = json.loads(inputs["compact-cells.json"])
    case = next(c for c in geometry["cases"] if c["id"] == TAG)
    routes = [r for r in json.loads(inputs["colour-routes.json"])["routes"] if r["fixture"] == TAG]
    internal = geometry["internal"]
    guides = guide_check(case, internal, routes)
    formation = case["formation"]
    source, receiver = formation["source_offset"], formation["receiver_offset"]
    assert (source, formation["partner_offset"], receiver) == (1431127786, 1431127797, 1431127787)
    write = charged_write(DOUBLE, VACANT)
    p_herald = sum(value**2 for (_, _, left, right), value in write.items()
                   if left == WEAK_DOWN and right == WEAK_UP)
    assert p_herald == sp.S.Half
    n, edges = graph(case, internal, 5)
    assert (n, len(edges)) == (552, 1437)
    a, b = np.asarray(edges).T
    adjacency = coo_matrix((np.ones(2*len(a)), (np.r_[a, b], np.r_[b, a])), shape=(n, n))
    h = csgraph.laplacian(adjacency).tocsr()/2
    stations = [c["offset"] for c in case["cells"]]
    sm = stations.index(source)*12
    rm = stations.index(receiver)*12
    source_ports = np.eye(n, dtype=complex)[:, sm:sm+12]
    t = 4
    evolved = expm_multiply(-1j*t*h, source_ports)
    other, tail = independent_flight(h, source_ports, t)
    np.testing.assert_allclose(evolved, other, atol=3e-12)
    flight = evolved[rm:rm+12]
    src_path = _cycle(internal, case["source"]["gateway"])
    rec_path = _cycle(internal, case["cells"][stations.index(receiver)]["mouths"][0])
    u, values, vh = np.linalg.svd(flight)
    V = vh.conj().T
    # Set aperture phases using a source address so saved detector counts are
    # invariant to an eigensolver's arbitrary singular-vector phases.
    for j in range(2):
        chosen = np.argmax(abs(V[:, j]))
        phase = np.exp(-1j*np.angle(V[chosen, j]))
        V[:, j] *= phase; u[:, j] *= phase
    dark = np.array([0, 0, 0, 0, -1, 2, 2, -1, 0, -1, -1, 0])/sqrt(12)
    np.testing.assert_allclose(h @ (source_ports @ dark), 3*(source_ports @ dark), atol=1e-14)
    np.testing.assert_allclose(flight @ dark, 0, atol=1e-12)
    ratio = values[1]/values[0]
    encoded = np.column_stack((ratio*V[:, 0] + sqrt(1-ratio**2)*dark, V[:, 1]))
    rng = np.random.default_rng(SEED)
    best = tomography(encoded, u[:, :2], flight, src_path, rec_path, float(p_herald), rng)
    # A second comparison fixes the *mean* energy for every source superposition
    # using nonadjacent internal ports of the same degree, with attenuation only
    # at the receiver. Measure its energy second moment to expose its limitation.
    local_ports = np.eye(12, dtype=complex)[:, [1, 3]]
    initial = source_ports @ local_ports
    mean_h = initial.conj().T @ (h @ initial)
    second_h = (h @ initial).conj().T @ (h @ initial)
    np.testing.assert_allclose(mean_h, 2.5*np.eye(2))
    restricted = flight @ local_ports
    left, singular, right_h = np.linalg.svd(restricted, full_matrices=False)
    projector = np.eye(12)-left @ left.conj().T
    spare = projector[:, np.argmax(np.diag(projector).real)].copy()
    spare /= np.linalg.norm(spare)
    ratio = singular[1]/singular[0]
    receiver_code = np.column_stack((ratio*left[:, 0]+sqrt(1-ratio**2)*spare, left[:, 1])) @ right_h
    matched = tomography(local_ports, receiver_code, flight, src_path, rec_path, float(p_herald), rng)
    rotation = coordinate_turn(u[:, :2], case["cells"][stations.index(receiver)]["mouths"],
                               internal, float(p_herald), values[1]**2, rng)
    return {"tag": TAG, "source": [source, case["source"]["gateway"]],
            "partner": [formation["partner_offset"], case["partner"]["gateway"]],
            "receiver_cell": receiver, "input_sha256": hashes, "free_exposure": t, "native_ports": n,
            "native_seams": len(edges), "original_partner_upper_probability": str(p_herald),
            "code_charge_Q_over_e": -1, "complete_guide_rank_check": guides,
            "flight_crosscheck": {"maximum_degree": int(2*max(h.diagonal())), "steps":16,
                                  "Taylor_degree":22, "exact_arithmetic_operator_tail_bound": float(tail),
                                  "independent_numeric_agreement_atol": 3e-12},
            "receiver_transfer_singular_values_squared": np.round(values[:5]**2, 10).tolist(),
            "source_inward_compile_path": src_path, "receiver_compile_path": rec_path,
            "balanced_source": best,
            "native_receiver_rotation_of_balanced_code": rotation,
            "matched_mean_energy_source": {"source_ports": [1, 3],
                "source_mean_energy_matrix": mean_h.real.tolist(),
                "source_second_energy_moment_matrix": second_h.real.tolist(),
                "unfiltered_receiver_singular_values_squared": np.round(singular**2, 10).tolist(),
                **matched},
            "simulated_bank_size": RELEASES, "seed": SEED,
            "scope": "Commissioned free homogeneous exchange on matched strict births. X, Y and Z are coherent orbital analyzers. Their link to geometric rotations, a common bulk momentum and intrinsic spin remains unmeasured."}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    reading = json.dumps(run(), indent=2) + "\n"
    target = HERE/"transport.json"
    if args.write:
        target.write_text(reading)
    else:
        assert target.read_text() == reading
    print("Verified fixed-charge orbital tomography after free flight and the three directed guide spectra.")
