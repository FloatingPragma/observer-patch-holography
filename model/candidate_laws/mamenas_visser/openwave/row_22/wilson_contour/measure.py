"""Read a fundamental colour contour with independently booked end clocks."""
import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_22.colour_clock import farthest_path
from model.executable_model import carrier

HERE = Path(__file__).resolve().parent
EYE = np.eye(3)
ACTIVE = 8 / 27
VISITS = (0, 1, 2, 4, 16, 64, 256, 512)
SHOTS = 2**26
LABS = (288743, 288761)


def rotation(generators, left, right):
    a, b = sorted((left, right))
    seam = law.seam_terms(generators[a % 12], generators[b % 12])
    u = law.seam_unitary(seam, math.sqrt(2))[:3, :3]
    if np.linalg.norm(u.imag) > 1e-12 or np.linalg.norm(u.T @ u - EYE) > 1e-12:
        raise ArithmeticError("the fixed-sector controller must be a real rotation")
    return u.real


def terminal(generators, board, port):
    neighbour = min(q for q in board.neighbours[port] if port // 12 == q // 12)
    r = rotation(generators, port, neighbour)
    axis = np.array([r[2, 1] - r[1, 2], r[0, 2] - r[2, 0], r[1, 0] - r[0, 1]])
    axis /= np.linalg.norm(axis)
    cosine = (np.trace(r) - 1) / 2
    q = math.sqrt(1 - 2 * ACTIVE * (1 - ACTIVE) * (1 - cosine))
    return (1 - ACTIVE) * EYE + ACTIVE * r, axis, q, sorted((port, neighbour))


def overlap(connector, near, far):
    early = far @ connector
    late = connector @ near
    return np.vdot(late, early) / 3


def row(generators, board):
    path = farthest_path(board)
    near, left_axis, qa, near_seam = terminal(generators, board, path[0])
    stops = sorted(set([r for r in (1, 2, 3, 4, 8) if r < len(path)] + [len(path) - 1]))
    connector = EYE.copy()
    shells = []
    for r, (a, b) in enumerate(zip(path, path[1:]), 1):
        connector = rotation(generators, a, b) @ connector
        if r not in stops:
            continue
        far, right_axis, qb, far_seam = terminal(generators, board, b)
        same = float((right_axis @ connector @ left_axis) ** 2)
        records = {}
        for t in VISITS:
            u = np.linalg.matrix_power(near, t)
            v = np.linalg.matrix_power(far, t)
            w = overlap(connector, u, v)
            if abs(w.imag) > 1e-12 or abs(w.real - same/3) > qa**t + qb**t + 1e-11:
                raise ArithmeticError("a finite contour violates the contraction bound")
            records[str(t)] = round(float(w.real), 12)
        shells.append({"hops": r, "terminal": b, "clock_edges": [near_seam, far_seam],
                       "clock_contractions": [round(qa, 12), round(qb, 12)],
                       "axial_yes": round(same, 12), "native_X": records})
    return {"cells": board.cells, "path": path, "shells": shells}


def acquire(boards):
    # Disjoint cohorts. Each array preserves the complementary counted outcome.
    labs = {}
    for seed in LABS:
        rng = np.random.default_rng(seed)

        def bank(p):
            yes = int(rng.binomial(SHOTS, np.clip(p, 0, 1)))
            return [yes, SHOTS - yes]

        stations = {}
        for board in boards:
            data = []
            for sh in board["shells"]:
                r = sh["hops"]
                reads = {}
                for t, x in sh["native_X"].items():
                    step = int(t)
                    reads[t] = {
                        "X": bank((1 + x) / 2), "Y": bank(.5),
                        "area_X": bank((1 + x * .5**(r * step)) / 2)}
                data.append({"hops": r, "axial": bank(sh["axial_yes"]), "clock_reads": reads})
            stations[str(board["cells"])] = data
        # Blank with an inserted centre turn on one arm and a separately dephased arm.
        controls = {"centre_X": bank(.25), "centre_Y": bank((2 + math.sqrt(3))/4),
                    "dephased_X": bank(.5), "dephased_Y": bank(.5)}
        labs[str(seed)] = {"boards": stations, "controls": controls}
    return labs


def experiment():
    generators = law.generators(*law.port_vectors())
    boards = [row(generators, b) for b in (carrier.cell(), *(carrier.federation(i) for i in range(3)))]
    return {"candidate_sha256": hashlib.sha256(Path(law.__file__).read_bytes()).hexdigest(),
            "sector": 0, "active_probability": [8, 27], "shots": SHOTS, "visits": VISITS,
            "boards": boards, "simulated_labs": acquire(boards)}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--emit", action="store_true")
    args = parser.parse_args()
    actual = json.dumps(experiment(), indent=2) + "\n"
    if args.emit:
        print(actual, end="")
    elif actual != (HERE / "RECORDS.json").read_text():
        raise SystemExit("native contour records or sampled signs differ")
    else:
        print("The native contour and both stations' full records reproduce.")
