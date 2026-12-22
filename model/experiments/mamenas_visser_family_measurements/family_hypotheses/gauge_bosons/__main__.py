"""Compare booked endpoint operations, flat frames and reversible face connections."""

import argparse
import hashlib
import json
from itertools import combinations, pairwise
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser import candidate as mv
from model.executable_model import cell
from model.experiments.mamenas_visser_defect_catalogue.particle_search.colour_and_nucleons import pair_modes
from model.experiments.mamenas_visser_family_measurements.gauge_symmetry.__main__ import current
from model.experiments.mamenas_visser_family_measurements.nucleons import sphere
from . import native_order

HERE = Path(__file__).resolve().parent
N = 2**22
BOUND = 131_072
R = float(np.sqrt(np.log(2 * BOUND / .01) / (2 * N)))
SEEDS = (624901, 624907)
EYE = np.eye(3, dtype=complex)
CIRCULAR = np.array([1, 1j, 0]) / np.sqrt(2)
MODES = pair_modes()
NAMES = [f"g{i}" for i in range(1, 9)]
ASYM = {"g2", "g5", "g7"}
GROUPS = [sorted(ASYM), [g for g in NAMES if g not in ASYM], ["trace"]]
SETTINGS = ("material", "flat_frames", "common_axis", "same_booking_backwards",
            "commutator_off", "quadrupole")


def geometry():
    v = mv.port_vectors()[0]
    faces = []
    for a, b, c in cell().faces():
        if np.dot(np.cross(v[b] - v[a], v[c] - v[a]), v[a]) < 0:
            b, c = c, b
        faces.append((a, b, c))
    pairs = [(i, j, min(set(f) & set(g))) for (i, f), (j, g) in combinations(enumerate(faces), 2)
             if len(set(f) & set(g)) == 2]
    if len(faces) != 20 or len(pairs) != 30:
        raise ValueError("The booked carrier does not have the required face neighborhoods")
    return faces, pairs


def contour(face, base=None):
    k = 0 if base is None else face.index(base)
    data = face[k:] + face[:k]
    return (*data, data[0])


def covariant_frames(lab):
    if lab == 0:
        return [EYE] * 12
    gen = np.random.default_rng(624977)
    frames = []
    for _ in range(12):
        q, r = np.linalg.qr(gen.normal(size=(3, 3)) + 1j * gen.normal(size=(3, 3)))
        frames.append(q @ np.diag(np.diag(r) / abs(np.diag(r))))
    return frames


def signs_by_cut(source):
    tape = sphere.steps(source)
    return [{edge: sign for _, _, edge, sign in tape[lo:lo + 30]} for lo in (0, 42)]


def links(signs, sector, setting):
    q = current("canonical") if setting == "quadrupole" else None
    block = slice(3 * sector, 3 * sector + 3)
    matrices = {}
    for a, b in mv.LABELLING:
        s = np.sqrt(2.0) if signs[(a, b)] < 0 else 0.
        if q is None:
            u = mv.seam_kraus((a, b), s, commutator=setting != "commutator_off")[sector][block, block]
        else:
            u = mv.seam_unitary(mv.seam_terms(q[a], q[b]), s)[block, block]
        if setting == "common_axis":
            # The real booked SO(3) link and its fixed-axis control share all eigenvalues.
            angle = Rotation.from_matrix(u.real).magnitude()
            u = Rotation.from_rotvec([0., 0., angle]).as_matrix()
        matrices[(a, b)] = u
    if setting == "flat_frames":
        frames = [EYE] * 12
        for (a, b) in signs:  # the insertion order is the recorded booking order in this cut
            u = matrices[(a, b)]
            frames[a], frames[b] = u @ frames[a], u @ frames[b]
        matrices = {(a, b): frames[b] @ frames[a].conj().T for a, b in mv.LABELLING}
    directed = {}
    for (a, b), u in matrices.items():
        directed[a, b] = u
        directed[b, a] = u if setting == "same_booking_backwards" else u.conj().T
    return directed


def product(connection, route):
    value = EYE
    for edge in pairwise(route):
        value = connection[edge] @ value
    return value


def dark(a, b=EYE):
    """Probability of the dark port for a coherent choice of the two paths."""
    return np.vdot(a - b, a - b).real / 12


def binary(rng, p):
    if not -1e-11 <= p <= 1 + 1e-11:
        raise ArithmeticError("Invalid binary reading")
    return int(rng.binomial(N, np.clip(round(float(p), 12), 0., 1.)))


def split(rng, p):
    p = np.array(p).round(12)
    if np.min(p) < -1e-11 or abs(sum(p) - 1) > 1e-10:
        raise ArithmeticError("Incomplete reading")
    p = np.maximum(p, 0)
    return rng.multinomial(N, p / p.sum()).tolist()


def quadratures(rng, z):
    return [binary(rng, (1 + x) / 2) for x in (z.real, z.imag)]


def colour_outcomes(u, frame, rng):
    # Each local chart transforms the source, channel and output projectors together.
    templates = {g: frame @ v.reshape(3, 3) @ frame.conj().T for g, v in MODES.items()}
    result = []
    for g in NAMES:
        propagated = u @ templates[g] @ u.conj().T
        p = [sum(abs(np.vdot(templates[h], propagated))**2 for h in group) for group in GROUPS]
        result.append(split(rng, p))
    return result


def waypoint_probs(signs, face, marker, exchanged):
    """Independent native endpoint channels and an optional deterministic transfer."""
    at = {p: mv.SECTORS[1 - marker] / 3 for p in face}
    at[face[0]] = mv.SECTORS[marker] / 3
    failures, alive = [], 1.
    for a, b in pairwise(contour(face)):
        edge = tuple(sorted((a, b)))
        ks = mv.seam_kraus(edge, np.sqrt(2.0) if signs[edge] < 0 else 0.)
        left, right = mv.channel(ks, at[a]), mv.channel(ks, at[b])
        at[a], at[b] = (right, left) if exchanged else (left, right)
        yes = float(np.trace(mv.SECTORS[marker] @ at[b]).real)
        if min(abs(yes), abs(1 - yes)) > 1e-11:
            raise ValueError("Waypoint stock no longer has a sharp sector")
        yes = round(yes)
        failures.append(alive * (1 - yes))
        alive *= yes
    # Sector checks are nondemolition on these sharp stocks. The unmonitored
    # terminal-only cohort has the same material margins.
    terminal = float(np.trace(mv.SECTORS[marker] @ at[face[0]]).real)
    return [*failures, alive], terminal


def study(signs, sector, frames, rng, faces, pairs, setting):
    local = links(signs, sector, setting)
    connection = {(a, b): frames[b] @ u @ frames[a].conj().T for (a, b), u in local.items()}
    face_rows = []
    for face in faces:
        route = contour(face)
        forward, back = [product(connection, p) for p in (route, route[::-1])]
        polar = frames[route[0]] @ CIRCULAR
        amplitudes = [np.vdot(polar, u @ polar) for u in (forward, back)]
        face_rows.append({"dark_vs_idle": binary(rng, dark(forward)),
                          "forward_reverse_XY_plus": [quadratures(rng, z) for z in amplitudes],
                          "colour_outputs": colour_outcomes(forward, frames[route[0]], rng)})
    order = []
    for i, j, base in pairs:
        a, b = [product(connection, contour(faces[k], base)) for k in (i, j)]
        order.append(binary(rng, dark(a @ b, b @ a)))
    backtrack = [binary(rng, dark(connection[b, a] @ connection[a, b])) for a, b in mv.LABELLING]
    return {"faces": face_rows, "neighbour_order_dark": order, "backtrack_dark": backtrack}


def both_positive(a, b):
    return sum(min(x, y) / N > R for x, y in zip(a, b, strict=True))


def compare(labs):
    result = {}
    for setting in SETTINGS:
        totals = {"resolved_faces": 0, "resolved_neighbour_orders": 0, "resolved_backtracks": 0,
                  "peak_order_prob_by_lab": [0., 0.], "peak_pair": None, "cross_by_sector": [0, 0],
                  "peak_colour_cross_by_sector": [0., 0.]}
        blocks = []
        for cut in range(2):
            for sec in range(2):
                src = [lab["cuts"][cut][sec]["settings"][setting] for lab in labs]
                fs = [[f["dark_vs_idle"] for f in s["faces"]] for s in src]
                order = [s["neighbour_order_dark"] for s in src]
                face_count = both_positive(*fs)
                order_count = both_positive(*order)
                back_count = both_positive(*[s["backtrack_dark"] for s in src])
                totals["resolved_faces"] += face_count
                totals["resolved_neighbour_orders"] += order_count
                totals["resolved_backtracks"] += back_count
                idx = int(np.argmax(np.min(np.array(order), axis=0)))
                vals = [k[idx] / N for k in order]
                if totals["peak_pair"] is None or min(vals) > min(totals["peak_order_prob_by_lab"]):
                    totals.update(peak_order_prob_by_lab=vals, peak_pair=[cut, sec, idx])
                cross = []
                for face in range(len(fs[0])):
                    for g, name in enumerate(NAMES):
                        other = 1 if name in ASYM else 0
                        vals = [s["faces"][face]["colour_outputs"][g][other] for s in src]
                        cross.append(min(vals) / N)
                totals["cross_by_sector"][sec] += sum(x > R for x in cross)
                totals["peak_colour_cross_by_sector"][sec] = max(max(cross), totals["peak_colour_cross_by_sector"][sec])
                blocks.append([cut, sec, face_count, order_count, back_count])
        result[setting] = {**totals, "cut_sector_faces_orders_backtracks": blocks}
    return result


def edge_calibration(cuts, frames, rng):
    readings = []
    for signs in cuts:
        sectors = []
        for sector in range(2):
            two = {}
            for name in ("material", "common_axis"):
                edges = links(signs, sector, name)
                two[name] = [binary(rng, dark(frames[b] @ edges[a, b] @ frames[a].conj().T,
                                              frames[b] @ frames[a].conj().T)) for a, b in mv.LABELLING]
            sectors.append(two)
        readings.append(sectors)
    return readings


def run():
    raw = sphere.EXCERPT.read_bytes()
    archive = json.loads(raw)
    cuts = signs_by_cut(archive)
    faces, pairs = geometry()
    labs = []
    for lab, seed in enumerate(SEEDS):
        rng = np.random.default_rng(seed)
        frames = covariant_frames(lab)
        sectors_by_cut = []
        for signs in cuts:
            sector_rows = []
            for sector in range(2):
                waypoints = {}
                for setting, exchange in (("native", False), ("exchanged", True)):
                    rows = []
                    for face in faces:
                        outcomes, terminal = waypoint_probs(signs, face, sector, exchange)
                        rows.append([split(rng, outcomes), binary(rng, terminal)])
                    waypoints[setting] = rows
                settings = {s: study(signs, sector, frames, rng, faces, pairs, s) for s in SETTINGS}
                sector_rows.append({"waypoints": waypoints, "settings": settings})
            sectors_by_cut.append(sector_rows)
        labs.append({"seed": seed, "cuts": sectors_by_cut, "single_link_dark": edge_calibration(cuts, frames, rng)})
    # Count every recorded outcome, including binary complements and waypoint refusals.
    reported_frequencies = len(labs) * len(cuts) * 2 * (
        len(SETTINGS) * (len(faces) * (2 + 4 * 2 + 8 * 3) + len(pairs) * 2 + 30 * 2)
        + 2 * len(faces) * (4 + 2) + 2 * 30 * 2)
    if reported_frequencies > BOUND:
        raise ValueError("Multiplicity exceeds the published allowance")
    return {"schema": "oph.mv.gauge.face-order.v1", "source_sha256": hashlib.sha256(raw).hexdigest(),
            "level": archive["level"], "cell": archive["cell"], "shots": N, "confidence_family": .99,
            "reported_frequencies": reported_frequencies, "hoeffding_radius": R,
            "source_signs_by_cut_in_edge_order": [[s[e] for e in mv.LABELLING] for s in cuts],
            "edges": list(map(list, mv.LABELLING)), "outward_faces": list(map(list, faces)),
            "adjacent_face_indices_and_base": list(map(list, pairs)), "colour_inputs": NAMES,
            "colour_classes": GROUPS, "waypoint_record": "first refusal 1,2,3 or all passed, and terminal-only yes",
            "binary_complement": "shots minus stored count", "sector_order": [0, 1],
            "summary": compare(labs), "labs": labs,
            "held_native_single_port": native_order.study([covariant_frames(i) for i in range(2)])}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--verify-archive", type=Path, help="also reread the three source cells from the sphere archive")
    args = parser.parse_args()
    if args.verify_archive:
        if (sphere.extract(args.verify_archive) != json.loads(sphere.EXCERPT.read_bytes()) or
                native_order.extract(args.verify_archive) != json.loads(native_order.RAW.read_bytes())):
            raise SystemExit("Sphere excerpt differs.")
    data = run()
    path = HERE / "results.json"
    encoded = json.dumps(data, ensure_ascii=False, separators=(",", ":")) + "\n"
    if args.check:
        if path.read_text() != encoded:
            raise SystemExit("Gauge-loop receipt differs.")
        print("Both gauge-loop banks reproduced exactly.")
    else:
        path.write_text(encoded)
        print(json.dumps(data["summary"], indent=2))


if __name__ == "__main__":
    main()

