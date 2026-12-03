"""Follow the received Level 202 lower stock into a vacuum chamber and test mobility."""

from collections import deque
from hashlib import sha256
from math import atan2, log, sqrt
from pathlib import Path

if not __package__:
    import sys
    sys.path.insert(0, str(Path(__file__).resolve().parents[7]))
from model.candidate_laws.reciprocal_seam_history.inputs import archive_data, science_module
import argparse
import json
import sys

import numpy as np
import networkx as nx
import sympy as sp
from scipy.linalg import expm

HERE = Path(__file__).resolve().parent
RESEARCH = next(p for p in HERE.parents if (p / "Lean/Geometry").is_dir())
sys.path.insert(0, str(RESEARCH))
from model.experiments.joined_seam.current_epoch import oriented_cell_frames
from model.experiments.joined_seam.replay import KAPPA, LOADS, charged_double_echo
from model.candidate_laws.reciprocal_seam.openwave.row_02.compact_lepton_tag import compile_rotation, enact


def compact_column(edges, mouths, entry):
    """Select the first adjacent address with a nonzero rational compact projection."""
    a = sp.zeros(12)
    for i, j in edges:
        a[i, j] = a[j, i] = 1
    eye = sp.eye(12)
    basis = sp.Matrix.hstack(*(a + eye).col_join(eye[mouths, :]).nullspace())
    projector = basis * (basis.T * basis).inv() * basis.T
    assert projector**2 == projector and projector.rank() == 2
    target = next(i for i in range(12) if a[entry, i] and projector[i, i])
    column = projector[:, target]
    assert projector[:, entry].is_zero_matrix
    assert all(column[i] == 0 for i in mouths)
    assert (a + eye) * column == sp.zeros(12, 1)
    return target, column, projector[target, target]


def pulses(edges, entry, vector):
    """Real rotations on native edges collecting the specified mode at the entry."""
    parents = {entry: None}
    order = [entry]
    queue = deque(order)
    while queue:
        a = queue.popleft()
        for b in sorted(j if a == i else i for i, j in edges if a in (i, j)):
            if b not in parents:
                parents[b] = a
                queue.append(b)
                order.append(b)
    values = vector.copy()
    schedule = []
    for b in reversed(order[1:]):
        a = parents[b]
        if values[b] != 0:
            angle = atan2(values[b], values[a])
            schedule.append((a, b, angle))
            values[a] = np.hypot(values[a], values[b])
            values[b] = 0
    assert np.isclose(values[entry], 1)
    return schedule


def select(stock, schedule, inverse=False):
    vacancy_rotation = science_module("birth_vacancy_recoil").vacancy_rotation
    for a, b, angle in reversed(schedule) if inverse else schedule:
        stock = vacancy_rotation(stock, a, b, -angle if inverse else angle)
    return stock


def generator(size, edges):
    """Double the one-stock Hamiltonian to keep every entry integral."""
    twice = sp.zeros(size)
    for a, b in edges:
        twice[a, a] += 2 * KAPPA + 1
        twice[b, b] += 2 * KAPPA + 1
        twice[a, b] -= 1
        twice[b, a] -= 1
    return twice


def identity_controls(edges, mouths, column, twice, lifted):
    """Check species sensitivity of the seam meters and rotate the compact orbital."""
    # Apply the seven-stock exchange and load meters on both ends of an
    # actual seam, then restrict to one occupied end. This checks all five
    # code columns, including the charged and neutral weak controls.
    labels = [(a, b) for a in range(7) for b in range(7)]
    local = sp.zeros(49)
    for j, (a, b) in enumerate(labels):
        local[j, j] += 2*KAPPA*(LOADS[a]-LOADS[b])**2 + 1
        local[labels.index((b, a)), j] -= 1
    assert local[:, labels.index((0, 0))].is_zero_matrix
    code = [a for a, load in enumerate(LOADS) if load == 1]
    indices = [labels.index(pair) for pair in [(a, 0) for a in code] + [(0, a) for a in code]]
    block = sp.Matrix([[2*KAPPA+1, -1], [-1, 2*KAPPA+1]])
    assert local.extract(indices, indices) == sp.kronecker_product(block, sp.eye(5))
    assert local.extract(sorted(set(range(49))-set(indices)), indices).is_zero_matrix
    assert twice * lifted == 86 * lifted

    # Rotate the pattern through the three material mouths by whole-stock
    # swaps. The programmed rotation acts coherently on the entire orbital.
    mesh = nx.Graph(edges)
    maps = [p for p in nx.algorithms.isomorphism.GraphMatcher(mesh, mesh).isomorphisms_iter()
            if all(p[m] == mouths[(i+1) % 3] for i, m in enumerate(mouths))]
    assert len(maps) == 1
    perm = [maps[0][i] for i in range(12)]
    frame = np.array(oriented_cell_frames()[0], dtype=float)
    rotation = frame[:, perm] @ np.linalg.pinv(frame)
    np.testing.assert_allclose(rotation @ frame, frame[:, perm], atol=1e-12)
    np.testing.assert_allclose([np.linalg.det(rotation), np.trace(rotation)], [1, 0], atol=1e-12)
    word = compile_rotation(mesh, perm, 0)
    fringes = []
    for turns in (1, 2, 3):
        routed = enact(12, word*turns, mesh)
        turned = sp.zeros(12, 1)
        for before, after in enumerate(routed):
            turned[after] = column[before]
        fringes.append(column.dot(turned) / column.dot(column))
    assert fringes == [-sp.S.Half, -sp.S.Half, 1] and routed == list(range(12))
    return {"one_stock_codes_with_identical_work_and_flight": code,
            "clock_energy_for_each_code": [43]*len(code),
            "stock_permutation_after_one_third_turn": perm,
            "native_swap_word_per_third_turn": word,
            "real_return_overlap_after_120_240_360_degrees": list(map(str, fringes)),
            "relative_bright_probability_after_120_240_360_degrees":
                [str((1+value)/2) for value in fringes]}


def experiment():
    _slice = science_module("birth_vacancy_route")._slice
    chart = science_module("exchange_rings").chart
    measure = science_module("birth_zero_exchange").measure
    route = science_module("birth_vacancy_route").route
    vacancy_rotation = science_module("birth_vacancy_recoil").vacancy_rotation
    fixture = 4293383343
    inputs = ["compact-cells.json", "material-ports.json", "birth-zero-exchange.json",
              "birth-vacancy-recoil.json"]
    hashes = {name: sha256((archive_data() / name).read_bytes()).hexdigest() for name in inputs}
    geometry = json.loads((archive_data() / inputs[0]).read_bytes())
    frames = json.loads((archive_data() / inputs[1]).read_bytes())
    registered = json.loads((archive_data() / inputs[3]).read_bytes())
    case = next(case for case in geometry["cases"] if case["id"] == fixture)
    edges = geometry["internal"]
    flight = measure()
    custody = route(case, edges)
    assert custody == registered["custody"] and custody["path"][0] == flight["pulse_and_pointer"]
    assert charged_double_echo()["blank_columns_verified"] == 49
    owner, entry = custody["path"][-1]
    nodes = _slice(case["board"], ["--station", str(owner)], 1, 4)
    mouths = chart(frames, case["board"], owner)
    tagged_chart = {c["offset"] for c in case["cells"]}
    neighbors = []
    for gate in nodes[owner]["neighbors"]:
        peer = gate["offset"]
        back = nodes[peer]["neighbors"][gate["reverse_slot"]]
        assert back["offset"] == owner and back["reverse_slot"] == gate["slot"]
        assert all(g["verified"] and g["enrolled"] and g["peer_enrolled"] for g in (gate, back))
        if peer not in tagged_chart:
            peer_mouths = chart(frames, case["board"], peer)
            neighbors.append((peer, mouths[gate["slot"]], peer_mouths[gate["reverse_slot"]]))
    assert len(neighbors) == 2
    aim, column, accept = compact_column(edges, mouths, entry)
    vec = np.array(column, dtype=float).ravel() / sqrt(float(accept))
    schedule = pulses(edges, entry, vec)
    unprepared = np.eye(12, dtype=complex)[entry]
    np.testing.assert_allclose(select(unprepared, schedule, True), vec, atol=1e-13)
    # Executable rank-one reader. The inward full swap takes the arriving stock
    # to aim. Undo the selector after reading its bright port to recover the mode.
    prob_select = abs(select(np.eye(12, dtype=complex)[aim], schedule)[entry])**2
    assert abs(prob_select - float(accept)) < 1e-13
    inside = [(12*i+a, 12*i+b) for i in range(3) for a, b in edges]
    crossings = [(a, 12*(i+1)+b) for i, (_, a, b) in enumerate(neighbors)]
    integer = column * sp.ilcm(*(v.q for v in column))
    lifted = integer.col_join(sp.zeros(24, 1))
    for mask in range(4):
        exposed = [e for i, e in enumerate(crossings) if mask & (1 << i)]
        assert generator(36, inside + exposed) * lifted == 86 * lifted
    twice = generator(36, inside + crossings)
    h = np.array(twice, dtype=float) / 2
    state = np.r_[vec, np.zeros(24)].astype(complex)
    parked = custody["chart_vacancy_after"]
    assert parked == custody["path"][-2]
    # Act on the chamber and two staged vacant neighbors. Hold the entrance to
    # the occupied birth chart, including every other contact of the parked port.
    rng = np.random.default_rng(4293383343)
    bank = 16384
    p_arrive = flight["receiver_port_probability_before_pulse"]

    def enroll():
        reject = int(rng.negative_binomial(bank, float(accept)))
        misses = int(rng.negative_binomial(bank + reject, p_arrive))
        return {"repeated_births": bank + reject + misses, "receiver_arrivals": bank + reject,
                "compact_accepts": bank}

    loads = rng.multinomial(bank, abs(state)**2)
    degrees = np.diag(h) / (KAPPA + 0.5)
    contrast = float(KAPPA * (loads @ degrees) / bank)
    seam_books = []
    for a, b in edges:
        anti = abs(state[a] - state[b])**2 / 2
        cohort = enroll()
        seam_books.append({"edge": [a, b], **cohort, "exchange_yes": int(rng.binomial(bank, anti))})
    estimate = contrast + sum(x["exchange_yes"] for x in seam_books)/bank
    width = sqrt(len(edges) * log(200)/(2*bank))
    # In these states the load ledger has five hits per occupied preparation,
    # none per empty preparation. Non-chamber seams have exactly zero support.
    assert contrast == 40
    assert abs(estimate - 43) < width
    clock = []
    for t in (1/64, 1/32):
        # Split one stock across the evacuated entrance seam, then rotate one
        # branch into the mode on the chamber. The parked stock has zero active
        # edges. Look at its interference with the returned chamber stock.
        paths = np.zeros(37, dtype=complex)
        paths[entry] = 1
        paths = vacancy_rotation(paths, entry, 36, -np.pi/4)
        paths = select(paths, schedule, True)
        paths[:36] = expm(-1j*t*h) @ paths[:36]
        paths = select(paths, schedule)
        axes = []
        for phase in (0, -np.pi/2):
            output = paths.copy()
            output[36] *= np.exp(1j*phase)
            output = vacancy_rotation(output, entry, 36, np.pi/4)
            p = abs(output[entry])**2
            axes.append({**enroll(), "park_phase": phase, "bright": int(rng.binomial(bank, p))})
        cosine, sine = [2*r["bright"]/bank - 1 for r in axes]
        frequency = atan2(sine, cosine)/t
        # Four Bernoulli pointers together have 99% Hoeffding coverage. A
        # bounding disk around the measured X,Y pair bounds the phase error.
        radius = sqrt(2) * sqrt(2*log(800)/bank)
        uncertainty = np.arcsin(radius / np.hypot(cosine, sine))/t
        assert frequency - uncertainty <= 43 <= frequency + uncertainty
        clock.append({"exposure": t, "axes": axes, "frequency": frequency,
                      "simultaneous_99_interval": [frequency-uncertainty, frequency+uncertainty]})
    # A spatial phase step between cells is an impulse comparator. Even
    # arbitrary cell-wise phases preserve the compact line. A point release
    # at an open mouth demonstrates that the remote detector can see uptake.
    positive = np.eye(36, dtype=complex)[crossings[0][0]]
    distant = np.zeros(36); distant[12:] = 1
    assert (sp.diag(*[0]*12, *[1]*24) * twice - twice * sp.diag(*[0]*12, *[1]*24)) * lifted == sp.zeros(36, 1)
    remote = []
    for label, launch in (("accepted_compact", state), ("direct_open_mouth", positive)):
        outgoing = expm(-1j*h/4) @ launch
        probability = float(distant @ abs(outgoing)**2)
        if label == "accepted_compact":
            assert probability < 1e-25
            books = enroll()
        else:
            assert probability > 1e-4
            # Receipt at the entrance followed by verified internal full swaps
            # to the named open mouth on a vacant cell. No compact selection.
            misses = int(rng.negative_binomial(bank, p_arrive))
            books = {"repeated_births": bank+misses, "receiver_arrivals": bank}
        hits = int(rng.binomial(bank, probability))
        assert (hits == 0) == (label == "accepted_compact")
        remote.append({"preparation": label, **books, "open_mouth_control_port": crossings[0][0],
                       "exposure": 0.25, "terminal_trials": bank, "remote_hits": hits,
                       "remote_probability": 0 if label == "accepted_compact" else probability})
    empty_reference = {"preparations": bank, "total_load_hits": 0, "antisymmetric_hits": 0}
    assert LOADS[0] == 0 and integer.dot(integer) > 0
    return {"fixture": fixture, "source": flight["source"], "partner": flight["partner"],
            "receiver": flight["pulse_and_pointer"], "receiver_arrival_probability": p_arrive,
            "full_swaps_under_custody": custody["swap_count"], "chamber": owner, "entry": entry,
            "parked_reference": parked, "external_mouths": mouths, "open_neighbors": neighbors,
            "inward_port": aim, "conditional_mode_probability": str(accept),
            "compact_acceptance_per_incoming_birth": p_arrive*float(accept),
            "unnormalized_mode": list(map(int, integer)), "native_vacuum_energy": 0,
            "native_compact_energy": 43, "conditional_load_bank": {**enroll(), "hits": loads.tolist()},
            "contrast_energy": contrast, "exchange_banks": seam_books, "total_energy_estimate": estimate,
            "total_energy_99_interval": [estimate-width, estimate+width],
            "clock": clock, "remote_position_comparison": remote, "empty_reference": empty_reference,
            "identity_controls": identity_controls(edges, mouths, column, twice, lifted),
            "input_sha256": hashes}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = experiment()
    path = HERE / "chamber.json"
    if args.write:
        path.write_text(json.dumps(result, indent=2) + "\n")
    else:
        assert json.loads(path.read_bytes()) == json.loads(json.dumps(result))
    print(f"Verified the received compact charge, vacuum energy and remote readers on tag {result['fixture']}.")
