"""Post-settlement Ramsey assay at observer 13 on the registered 320-owner pilot.

From RER run this file with --output PATH and optionally --table tables.bin.
The new path meter acts on the material at the local mouth of the changed seam.
"""
import argparse
import json
import math
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np

from model.candidate_laws.reciprocal_seam.experiments.neutral_current.native_preparation import NativePreparation, TABLE_HASH, build_table
from model.experiments.joined_seam.current_epoch import oriented_cell_frames


OBSERVER = 13
PEER = 10
SHOTS = 65_536
METER_SEED = 13081020
PAULI = np.array([[[0, 1], [1, 0]], [[0, -1j], [1j, 0]], [[1, 0], [0, -1]]])


def local_stock(runner, rows):
    """Keep the local vacuum and weak doublet; trace the actual singlet partner."""
    local = rows[OBSERVER]
    density = np.zeros((3, 3), dtype=complex)
    if local[1] == 0 and local[2] == 0:
        density[0, 0] = 1
        return density, None
    if local[2] != 2 or local[1] != 1:
        raise ValueError("Unrecognized material at the receiver")
    partner = int(runner.graph[OBSERVER, local[3]])
    if (rows[partner, 2] != 2
            or int(runner.graph[partner, rows[partner, 3]]) != OBSERVER):
        raise ValueError("Formed stock lacks a reciprocal surviving partner")
    singlet = np.array([0, 1, -1, 0]) / math.sqrt(2)
    coefficients = singlet.reshape(2, 2)
    density[1:, 1:] = coefficients @ coefficients.conj().T
    return density, partner


def port_projector(port):
    _, weak_frame = oriented_cell_frames()
    direction = np.asarray(weak_frame[:, port].evalf(), dtype=float).ravel()
    direction /= np.linalg.norm(direction)
    weak = (np.eye(2) + np.tensordot(direction, PAULI, axes=1)) / 2
    if not np.allclose(weak @ weak, weak) or not np.isclose(np.trace(weak), 1):
        raise ValueError("Native weak port is not a rank-one projector")
    projector = np.zeros((3, 3), dtype=complex)
    projector[1:, 1:] = weak
    return projector


def meter(density, turn, dephased=False):
    # New meter path 0 is idle and path 1 applies the native local turn.
    # It never addresses the distant source, the partner or any receipt bit.
    controlled = np.zeros((6, 6), dtype=complex)
    controlled[:3, :3] = np.eye(3)
    controlled[3:, 3:] = turn
    pointer = np.eye(2) / 2 if dephased else np.ones((2, 2)) / 2
    final = controlled @ np.kron(pointer, density) @ controlled.conj().T
    reduced = np.trace(final.reshape(2, 3, 2, 3), axis1=1, axis2=3)
    return {name: float(np.trace((np.eye(2) + pauli) @ reduced).real / 2)
            for name, pauli in zip(("X", "Y"), PAULI[:2], strict=True)}


def experiment(runner):
    slot = runner.graph[OBSERVER].tolist().index(PEER)
    port = int(runner.ports[OBSERVER, slot])
    projector = port_projector(port)
    vacuum = np.diag([1, 0, 0]).astype(complex)
    weak_space = np.diag([0, 1, 1])
    sources = {}
    stocks = {}
    for label, (a, b) in {"double_vacancy": (2, 0), "vacancy_double": (0, 2),
                           "single_single_control": (1, 1)}.items():
        rows = runner.run({8: (a, -1, -1, -1), 20: (b, -1, -1, -1)})
        density, partner = local_stock(runner, rows)
        sources[label] = {"load_8": a, "load_20": b, "settled_load_13": int(rows[13, 1]),
                          "partner_13": partner, "native_terminal_status_13": int(rows[13, 22])}
        stocks[label] = density
    if (sources["double_vacancy"]["partner_13"] != PEER
            or not np.array_equal(stocks["vacancy_double"], vacuum)
            or not np.array_equal(stocks["single_single_control"], vacuum)):
        raise ValueError("The registered preparations no longer realize the test")
    stocks.update(port_eigenstate_control=projector,
                  weak_dark_control=weak_space - projector,
                  pointer_dephased_control=stocks["double_vacancy"])
    rng = np.random.default_rng(METER_SEED)
    panels = {}
    for label, density in stocks.items():
        panels[label] = {}
        for sign, command in [(0, "idle"), (1, "positive"), (-1, "negative")]:
            theta = sign * math.pi / 6
            turn = np.eye(3) + np.expm1(-1j * theta) * projector
            dephased = label == "pointer_dephased_control"
            probabilities = meter(density, turn, dephased)
            # Independent overlap calculation for the sign and trace conventions.
            overlap = 0 if dephased else np.trace(turn @ density)
            expected = {"X": (1 + np.real(overlap))/2, "Y": (1 + np.imag(overlap))/2}
            if any(not np.isclose(probabilities[k], expected[k], atol=1e-12) for k in expected):
                raise ValueError("Pointer analysis disagrees with the local port overlap")
            panels[label][command] = {}
            for axis, probability in probabilities.items():
                p = min(1., max(0., probability))
                panels[label][command][axis] = {"probability": p, "plus": int(rng.binomial(SHOTS, p))}
    radius = math.sqrt(math.log(2 * len(stocks) * 3 * 2 / 0.05)/(2 * SHOTS))
    return {
        "release": "20261201-coupled-v2", "board_seed": runner.seed,
        "pilot_rows_sha256": runner.untreated_hash, "tables_sha256": TABLE_HASH,
        "kernel_sha256": runner.kernel_hash, "observer": OBSERVER, "peer": PEER,
        "observer_mouth_port": port, "sources": sources,
        "instrument": "After primary settlement, interrogate the untouched material at observer 13 on the local mouth of the 13-10 seam. A fresh coherent pointer applies the native signed port turn on path 1, idle on path 0. Either path acts identically on vacuum. Read pointer X or Y on separate preparations. The control settings are identical for all three remote load preparations. The partner is unmeasured.",
        "meter_calibration": "The three-dimensional receiver space here consists of vacuum and the weak doublet, the entire support of these preparations. The registered pulse convention is exp(+i theta H_p). Its weak block is exp(-i theta Q_p) for a rank-one weak projector Q_p. Aligned and orthogonal weak preparations calibrate the meter. Dephasing the path reference gives both quadratures probability one half.",
        "observer_scope": "This newly specified two-path meter measures the response of the settled stock. It has its own reference and fresh Born draws; it is outside the v2 archive. These are matched repeats of the same sealed preparation, with no post-settlement field propagation and no change to the repair dynamics. A single native port is not the reconstructed electric generator.",
        "shots_per_probability": SHOTS, "independent_meter_seed": METER_SEED,
        "simultaneous_95_frequency_radius": radius, "panels": panels,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--table", type=Path)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    with TemporaryDirectory(prefix="rs-later-port-") as directory:
        scratch = Path(directory)
        table = args.table or build_table(scratch)
        result = experiment(NativePreparation(scratch, table))
    args.output.write_text(json.dumps(result, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    main()
