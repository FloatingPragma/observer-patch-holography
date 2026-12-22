"""Compute the complete three-observer colour records conditional on native transport."""
from functools import cache
from hashlib import sha256
from itertools import product
import json
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation
from scipy.stats import beta

from model.candidate_laws.mamenas_visser import candidate
from model.executable_model import federation
from model.experiments.mamenas_visser_formation.reference import operators
from ...clock_readout import run_cli


HERE = Path(__file__).resolve().parent
ARCHIVE = HERE.parents[1] / "stock_transport" / "results.json"
PATH = (0, 1, 82, 72, 73)
HOLDS = (0, 1, 3, 7)
ARMS = ("returned_blank", "pair_exchange_idle", "pair_exchange")
TOL = 1e-10
ID = np.eye(3)


def bases():
    row, column = np.indices((3, 3))
    root = np.exp(2j * np.pi / 3)
    return [ID] + [root ** ((a * row**2 + row * column) % 3) / np.sqrt(3)
                   for a in range(3)]


@cache
def turn(edge, active, sector):
    p, q = [site % 12 for site in edge]
    local = operators(p, q, int(active))[sector]
    start = 3 * sector
    return local[start:start + 3, start:start + 3]


@cache
def frame(edge, active, sector):
    # Reader axes come from the enrolled port vectors, separately from the
    # full six-level formation Kraus matrices in turn().
    p, q = [site % 12 for site in edge]
    u, v = candidate.port_vectors()[sector][[p, q]]
    s = np.sqrt(2) if active else 0.0
    axis = -candidate.THETA * (s * (u + v) / 4 + s**2 * np.cross(u, v) / 8)
    return Rotation.from_rotvec(axis).as_matrix()


def arrivals(depth):
    """Every sign at the receiving end has unconditional one-step mass 1/4."""
    arrivals = []
    for signs in product("+-", repeat=depth):
        actual = ID
        axes = ID
        for i, sign in enumerate(signs):
            edge = PATH[i:i + 2]
            previous_axes = axes
            actual = turn(edge, sign == "-", 1) @ actual
            axes = frame(edge, sign == "-", 1) @ axes
        arrivals.append({
            "word": "".join(signs),
            "mark": actual,
            "axes": axes,
            "blank": turn(edge, signs[-1] == "-", 0),
            "blank_axes": frame(edge, signs[-1] == "-", 0),
            # Exchanging logical internal codes at departure maps the fixed
            # link basis to the traveller's current calibrated frame.
            "link_mark": turn(edge, signs[-1] == "-", 1) @ previous_axes,
        })
    return arrivals


def joint_law(branch, hold, arm):
    """Outputs M, H, L. Each cube is one normalized, complete ternary read."""
    axes = branch["axes"]
    logical_hold = axes.conj().T @ hold @ axes
    if arm == "returned_blank":
        trail_axes = branch["blank_axes"]
        trail_input = branch["blank"]
    else:
        trail_axes = ID
        trail_input = ID
    dual_hold = trail_axes @ logical_hold.conj() @ trail_axes.conj().T
    mark_input = branch["link_mark"] if arm == "pair_exchange" else branch["mark"]
    tables = []
    for basis in bases():
        measured_mark = basis.conj().T @ axes.conj().T @ hold @ mark_input
        measured_home = basis.T
        measured_link = basis.T @ trail_axes.conj().T @ dual_hold @ trail_input
        if arm == "pair_exchange":
            # Separate home reference is tracial after the local exchange.
            link_pair = abs(measured_mark @ measured_link.T)**2 / 3
            table = np.broadcast_to(link_pair[:, None, :] / 3, (3, 3, 3))
        else:
            home_pair = abs(measured_mark @ measured_home.T)**2 / 3
            if arm == "returned_blank":
                link_law = abs(measured_link[:, 0])**2
            else:
                # Far end of the supplied, untouched maximally entangled dimer.
                link_law = np.full(3, 1/3)
            table = home_pair[:, :, None] * link_law
        if abs(table.sum() - 1) > TOL:
            raise ArithmeticError("incomplete three-observer instrument")
        tables.append(table)
    return np.array(tables)


def fidelities(tables):
    home = sum(np.trace(table.sum(axis=2)) for table in tables)
    trail = sum(np.trace(table.sum(axis=1)) for table in tables)
    return [(home - 1) / 3, (trail - 1) / 3]


def upper_from_home(lower):
    if not 0 <= lower <= 1:
        raise ValueError("invalid home fidelity")
    if lower <= 1/9:
        return 1.
    return (np.sqrt(lower)/3 + np.sqrt((8/9) * (1 - lower)))**2


def transferred_intervals(archive, depth):
    tail = .01 / (2 * archive["confidence_family"])
    rows = []
    for lab in archive["labs"]:
        banks = lab["propagation"][str(depth)]["retained"]["basis_banks"]
        counts = []
        for bank in banks:
            # Recount the nine joint outcomes in every sign history that
            # reaches the detector. Other entries are binned first stays.
            reached = [np.asarray(row) for row in bank["history_counts"] if isinstance(row, list)]
            total = int(sum(row.sum() for row in reached))
            same = int(sum(np.trace(row) for row in reached))
            counts.append([same, total])
        lower = (sum(beta.ppf(tail, k, n - k + 1) for k, n in counts) - 1) / 3
        rows.append({"seed": lab["seed"], "same_and_arrived_per_basis": counts,
                     "home_fidelity_lower": float(lower),
                     "any_trail_decoder_fidelity_upper": float(upper_from_home(lower))})
    return rows


def dispositions(depth):
    rows = []
    for i in range(1, depth + 1):
        for signs in product("+-", repeat=i):
            word = "".join(signs)
            rows.append([word, PATH[i - 1], "first_stay", 4**(-i)])
            if i == depth:
                rows.append([word, PATH[i], "arrived", 4**(-i)])
    if sum(row[-1] for row in rows) != 1:
        raise ArithmeticError("route dispositions do not conserve starts")
    return rows


def run():
    """Replay exact Born-law calculations and propagate the prior simulated count intervals."""
    digest = sha256((HERE / "DESIGN.md").read_bytes()).hexdigest()
    if digest != (HERE / "DESIGN.sha256").read_text().split()[0]:
        raise ValueError("local design hash mismatch")
    archive = json.loads(ARCHIVE.read_text())
    if tuple(archive["path"]) != PATH or archive["graph_distances"] != list(range(5)):
        raise ValueError("transport source and declared route differ")
    board = federation(0)
    panels = []
    for depth in range(1, len(PATH)):
        site = PATH[depth]
        second = min(p for p in board.neighbours[site] if p // 12 == site // 12)
        hold_edge = (site, second)
        branches = arrivals(depth)
        readings = []
        for elapsed in HOLDS:
            hold = np.linalg.matrix_power(turn(hold_edge, True, 1), elapsed)
            for arm in ARMS:
                # All sign words reaching this site have the same mass.
                tables = sum(joint_law(branch, hold, arm) for branch in branches) / len(branches)
                home, trail = fidelities(tables)
                readings.append({"local_active_bookings": elapsed, "arm": arm,
                                 "conditional_tables_M_H_L": tables.tolist(),
                                 "home_fidelity": home, "trail_fidelity": trail})
        panels.append({"distance": depth, "site": site, "hold_seam": list(hold_edge),
                       "arrival_per_original_start": 2**(-depth),
                       "dispositions_word_site_status_probability": dispositions(depth),
                       "complementary_sector_at_terminal_given_arrival": 0,
                       "prior_counts_and_propagated_bounds": transferred_intervals(archive, depth),
                       "readings": readings})
    return {"schema": "mamenas-visser-gauss-link-v1",
            "design_sha256": digest, "transport_sha256": sha256(ARCHIVE.read_bytes()).hexdigest(),
            "path": list(PATH), "basis_order": ["z", "a0", "a1", "a2"],
            "quantities": "Calculated complete Born laws. Archived records are seeded draws.",
            "dual_comparison": "Conjugate of the held marked rotation in the enrolled frame",
            "panels": panels,
            "summary": {"depths": list(range(1, 5)), "local_holds": list(HOLDS),
                        "largest_trail_fidelity_upper_from_prior_counts": max(
                            row["any_trail_decoder_fidelity_upper"]
                            for panel in panels for row in panel["prior_counts_and_propagated_bounds"])}}


if __name__ == "__main__":
    run_cli(__file__, run)
