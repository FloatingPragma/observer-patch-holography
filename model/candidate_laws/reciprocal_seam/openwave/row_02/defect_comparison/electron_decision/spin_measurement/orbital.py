"""Compare charge-preserving pattern analyzers with geometric turns on the same received stock."""

import argparse
from hashlib import sha256
import json
from pathlib import Path

if not __package__:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[8]))
from model.candidate_laws.reciprocal_seam_history.inputs import science_module, tile_bytes
import sys

import networkx as nx
import numpy as np
import sympy as sp
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import laplacian
from scipy.sparse.linalg import expm_multiply

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from chamber import (compact_column, compile_rotation, enact, generator,
                     oriented_cell_frames, pulses, select)


def proper_half_turn(frame, signs, mesh):
    """Compile a π turn about a surveyed coordinate axis using native full swaps."""
    transform = sp.diag(*signs)
    port_map = []
    for i in range(12):
        target = transform * frame[:, i]
        port_map.append(next(j for j in range(12) if frame[:, j] == target))
    word = compile_rotation(mesh, port_map, 0)
    assert enact(12, word, mesh) == port_map
    assert transform.det() == 1 and transform.trace() == -1
    return word


def rotate_at_ports(vector, word):
    output = vector.copy()
    for a, b in word:
        output[a], output[b] = output[b], output[a]
    return output


def mark_pattern(vector, schedule, entrance):
    """Map one pattern to the entrance, mark that port's phase, and undo the map."""
    at_port = select(vector, schedule)
    at_port[entrance] *= -1
    return select(at_port, schedule, inverse=True)


def at_free_receiver(case, internal, word_a, word_b, rng, expected_point_arrival):
    """Compare coordinate turns on the whole untreated arrival, before chamber preparation."""
    graph = science_module("birth_exchange_audit").graph
    size, edges = graph(case, internal, radius=5)
    left, right = np.array(edges).T
    adjacency = coo_matrix((np.ones(2*len(edges)),
                            (np.r_[left,right], np.r_[right,left])), shape=(size,size))
    birth = np.zeros(size, dtype=complex)
    birth[case["source"]["gateway"]] = 1/np.sqrt(2)
    birth[12*case["partner_cell"]+case["partner"]["gateway"]] = -1/np.sqrt(2)
    after = expm_multiply(-2j*laplacian(adjacency).tocsr(), birth)
    receiver = case["formation"]["receiver_offset"]
    index = next(i for i,c in enumerate(case["cells"]) if c["offset"] == receiver)
    incident = after[12*index:12*(index+1)]
    np.testing.assert_allclose(abs(incident[1])**2, expected_point_arrival, atol=2e-13)
    arrival = float(np.vdot(incident,incident).real)
    a = rotate_at_ports(incident, word_a+word_b)
    compare = {}
    for name, b in (("opposite_order", rotate_at_ports(incident, word_b+word_a)),
                    ("one_turn_omitted", rotate_at_ports(incident, word_a))):
        # An added two-path control applies one already compiled permutation
        # on each arm after the coherent arrival. No port within the receiver
        # is resolved before the arms recombine. A click keeps the whole-cell tag.
        bright = float(np.linalg.norm(a+b)**2/(4*arrival))
        dark = float(np.linalg.norm(a-b)**2/(4*arrival))
        np.testing.assert_allclose(bright+dark, 1, atol=1e-12)
        if name == "opposite_order":
            assert np.array_equal(a,b)
            bright, dark = 1, 0
        else:
            assert 0.01 < dark < 0.99
        issued = 131072
        hits = int(rng.binomial(issued, arrival))
        dim = int(rng.binomial(hits, dark))
        compare[name] = {"incoming_strict_preparations": issued, "named_receiver_hits": hits,
                         "bright": hits-dim, "dark": dim, "conditional_dark_probability": dark}
    return {"receiver": receiver, "free_exposure": 4, "whole_cell_charge_probability": arrival,
            "reader": "Controlled order on the full receiver cell after undriven flight, with a two-path reference.",
            "compared_orders": compare}


def experiment():
    vacancy_rotation = science_module("birth_vacancy_recoil").vacancy_rotation
    receipt_path = HERE.parent / "chamber.json"
    receipt = json.loads(receipt_path.read_bytes())
    geometry_raw = tile_bytes()
    assert sha256(geometry_raw).hexdigest() == receipt["input_sha256"]["compact-cells.json"]
    geometry = json.loads(geometry_raw)
    target = next(c for c in geometry["cases"] if c["id"] == receipt["fixture"])
    assert target["formation"]["receiver_offset"] == receipt["receiver"][0]
    edges, ent, mouths = geometry["internal"], receipt["entry"], receipt["external_mouths"]
    aim, ray, _ = compact_column(edges, mouths, ent)
    assert aim == receipt["inward_port"]
    z = ray / sp.sqrt(ray.dot(ray))
    twice = generator(12, edges)
    # Only collective orbital profiles vary. The charge code stays lower at
    # every pulse. These two profiles share the same held-cell energy.
    constraints = (twice - 86*sp.eye(12)).col_join(sp.eye(12)[mouths, :])
    basis = sp.Matrix.hstack(*constraints.nullspace())
    assert basis.rank() == 2
    orthogonal = next((b-z*z.dot(b) for b in basis.columnspace() if not (b-z*z.dot(b)).is_zero_matrix))
    other = orthogonal / sp.sqrt(orthogonal.dot(orthogonal))
    modes = {"Z+": z, "Z-": other, "X+": (z+other)/sp.sqrt(2), "X-": (z-other)/sp.sqrt(2)}
    schedules = {}
    for label, exact in modes.items():
        value = np.asarray(exact, dtype=float).ravel()
        assert ((twice-86*sp.eye(12))*exact).applyfunc(sp.simplify).is_zero_matrix
        schedules[label] = pulses(edges, ent, value)
        root = np.eye(12, dtype=complex)[ent]
        np.testing.assert_allclose(select(root, schedules[label], True), value, atol=1e-12)

    # The sample counts are simulated repeated source enrollments, including
    # refused receiver and compact readings. No physical field is inserted.
    rng = np.random.default_rng(429338334301)
    def enroll():
        births = 131072
        arrivals = int(rng.binomial(births, receipt["receiver_arrival_probability"]))
        accepted = int(rng.binomial(arrivals, 1/3))
        return {"issued_births": births, "named_receiver_hits": arrivals, "compact_hits": accepted}

    panels = {}
    for label, mode in modes.items():
        panels[label] = {}
        psi = np.asarray(mode, dtype=complex).ravel()
        for analyzer in ("Z+", "X+"):
            prob = abs(select(psi, schedules[analyzer])[ent])**2
            finite = sp.simplify(mode.dot(modes[analyzer])**2)
            assert abs(prob-float(finite)) < 1e-11
            bank = enroll()
            panels[label][analyzer] = {**bank, "click_probability": str(finite),
                "clicks": int(rng.binomial(bank["compact_hits"], float(finite)))}

    mesh = nx.Graph(edges)
    frame = oriented_cell_frames()[0]
    word_a = proper_half_turn(frame, [1,-1,-1], mesh)
    word_b = proper_half_turn(frame, [-1,1,-1], mesh)
    # The two opposite orders have exactly equal action on all twelve port
    # columns. Consequently the order test applies also to arbitrary incoming
    # charged spatial profiles, independent of the preparation of this ray.
    assert enact(12, word_a+word_b, mesh) == enact(12, word_b+word_a, mesh)
    loop = word_a+word_b+word_a[::-1]+word_b[::-1]
    assert enact(12, loop, mesh) == list(range(12))
    def pattern_loop(state):
        for label in ("Z+", "X+", "Z+", "X+"):
            state = mark_pattern(state, schedules[label], ent)
        return state

    # Check that the reflections actually anticommute on the entire
    # two-dimensional code, including the phase of arbitrary superpositions.
    for mode in (z, other):
        state = np.asarray(mode, dtype=complex).ravel()
        np.testing.assert_allclose(pattern_loop(state), -state, atol=1e-12)
    fringe = {}
    for label, operation in (("surveyed_perpendicular_half_turns", lambda x: rotate_at_ports(x, loop)),
                             ("programmed_pattern_reflections", pattern_loop),
                             ("idle", lambda x: x)):
        # One lower stock over two coherent paths. Isolate the parked reference
        # and turn the active path. Recombine at the same material entrance.
        prepared = np.zeros(13, dtype=complex)
        prepared[ent] = 1
        split = vacancy_rotation(prepared, ent, 12, -np.pi/4)
        launched = select(split, schedules["Z+"], inverse=True)
        returned = operation(launched)
        decoded = select(returned, schedules["Z+"])
        ports = vacancy_rotation(decoded, ent, 12, np.pi/4)
        expect = 0 if label == "programmed_pattern_reflections" else 1
        np.testing.assert_allclose([abs(ports[ent])**2, abs(ports[12])**2],
                                   [expect, 1-expect], atol=1e-12)
        bank = enroll()
        fringe[label] = {**bank, "bright": expect*bank["compact_hits"],
                         "dark": (1-expect)*bank["compact_hits"], "exact_bright_probability": expect}
    return {"fixture": receipt["fixture"], "receiver": receipt["receiver"],
            "chamber": receipt["chamber"], "entrance": ent, "parked": receipt["parked_reference"],
            "parent_receipt_sha256": sha256(receipt_path.read_bytes()).hexdigest(),
            "shared_native_energy": 43, "fixed_internal_code": "weak lower, calibrated unit negative",
            "exact_Z_patterns": [[str(sp.simplify(v)) for v in m] for m in (z,other)],
            "analyzer_records": panels, "geometric_half_turn_pulses": [word_a, word_b],
            "order_fringe": fringe, "original_free_arrival": at_free_receiver(
                target, edges, word_a, word_b, rng, receipt["receiver_arrival_probability"])}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    current = json.dumps(experiment(), indent=2)+"\n"
    path = HERE / "orbital.json"
    if args.write:
        path.write_text(current)
    else:
        assert path.read_text() == current
    print("Verified two fixed-charge analyzers, opposite-order geometric turns and the sign-sensitive control.")
