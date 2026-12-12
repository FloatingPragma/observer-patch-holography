"""A colour hand on a parked compensator, calibrated from endpoint counts."""

import argparse
from hashlib import sha256
from itertools import combinations, product
import json
from math import acos, atan2, cos, pi, sin, sqrt
from pathlib import Path

import numpy as np

from model.candidate_laws.reciprocal_seam.electric import swap_term
from model.candidate_laws.reciprocal_seam.openwave.row_02.defect_comparison.blind_spectroscopy.phase_access import (
    port_pulses,
)
from model.experiments.joined_seam.current_epoch import oriented_cell_frames

HERE = Path(__file__).resolve().parent
FLAT = HERE.parents[1] / "release" / "readings.json"
LOWER = 5
COLOURS = (1, 2, 3)
# A tree C-L-R. Every permutation determines its unique link write given the opening.
WORDS = [w for w in product((*COLOURS, LOWER), repeat=3) if w.count(LOWER) == 1]
IDENTITY = np.eye(len(WORDS))


def outer(v):
    return np.outer(v, v.conj())


def frames():
    vv = [np.array(m.evalf(), dtype=float).T for m in oriented_cell_frames()]
    return [m / np.linalg.norm(m, axis=1)[:, None] for m in vv]


def pulse_pair(vw, j, t, repeats=1):
    """Net pulse on a stock at one address, using both antipodes."""
    opposite = int(np.argmin(np.linalg.norm(vw[0] + vw[0][j], axis=1)))
    pulses = port_pulses(vw, t / repeats)
    return tuple(
        np.linalg.matrix_power(pulses[opposite, 1][k], repeats)
        @ np.linalg.matrix_power(pulses[j, 1][k], repeats)
        for k in (0, 1)
    )


def controls():
    vw = frames()
    vv = vw[0]
    u = vv[0]
    j, k = next(
        (j, k)
        for j, k in combinations(range(1, 12), 2)
        if (u @ vv[j]) * (vv[j] @ vv[k]) * (vv[k] @ u) < -0.08
    )
    angle = acos(1 - 5 / (2 * (1 + 1 / sqrt(5))))
    left, right = pulse_pair(vw, k, angle), pulse_pair(vw, j, -angle)
    w = tuple(a @ b for a, b in zip(left, right, strict=True))
    axis = w[0] @ u
    marked = u
    reference = np.cross(marked, axis.conj())
    reference /= np.linalg.norm(reference)
    sign = pulse_pair(vw, 0, pi, 6)
    quarter = pulse_pair(vw, 0, pi / 2, 3)
    echo = tuple(a @ b @ a.conj().T for a, b in zip(w, quarter, strict=True))
    return (j, k, angle), np.column_stack((reference, marked)), sign, echo


def local(site, pulse):
    col, weak = pulse
    if abs(weak[0, 1]) > 1e-12:
        raise ValueError("Pulse does not preserve the lower")
    matrix = np.zeros_like(IDENTITY, dtype=complex)
    for i, w in enumerate(WORDS):
        if w[site] == LOWER:
            matrix[i, i] = weak[1, 1]
        else:
            for c in COLOURS:
                target = w[:site] + (c,) + w[site + 1 :]
                matrix[WORDS.index(target), i] = col[c - 1, w[site] - 1]
    return matrix


def exchange(site, chi):
    """Full native swap at site,site+1 at an arbitrary electric Fourier angle."""
    matrix = np.zeros_like(IDENTITY, dtype=complex)
    for i, w in enumerate(WORDS):
        s = swap_term(w[site], w[site + 1])
        target = w[:site] + (s.left, s.right) + w[site + 2 :]
        matrix[WORDS.index(target), i] = s.amplitude * np.exp(1j * chi * s.flux)
    return matrix


def turn(swap, b):
    return IDENTITY + np.expm1(-1j * b) * (IDENTITY - swap) / 2


def input_map(basis):
    """Logical tensor order: C colour, active colour, endpoint of active colour."""
    cols = []
    for m, a, side in product(range(2), repeat=3):
        col = np.zeros(len(WORDS), dtype=complex)
        for c, r in product(COLOURS, repeat=2):
            w = (c, r, LOWER) if side == 0 else (c, LOWER, r)
            col[WORDS.index(w)] = basis[c - 1, m] * basis[r - 1, a]
        cols.append(col)
    return np.column_stack(cols)


def circuit(b, chis=(0.0, 0.0)):
    ports, basis, sign, echo = controls()
    z, d = local(1, sign), local(1, echo)
    s = exchange(1, chis[1])
    h = turn(exchange(0, chis[0]), pi / 2)
    e = d.conj().T @ h @ d @ h
    transfer = s @ e @ s @ e
    bridge = input_map(basis)
    full = transfer @ z @ turn(s, b) @ z @ transfer
    return ports, basis, bridge, transfer, full


def readers():
    """Four calibrated three-colour bases of row 12."""
    a = np.arange(3)
    omega = np.exp(2j * pi / 3)
    return [np.eye(3)] + [
        omega ** (j * a[:, None] ** 2 + np.outer(a, a)) / sqrt(3) for j in range(3)
    ]


def tomography(rho, basis):
    lifted = basis @ rho @ basis.conj().T
    banks, estimate = [], -np.eye(3, dtype=complex)
    for q in readers():
        probs = (q.conj().T @ lifted @ q).diagonal().real
        banks.append(probs.tolist())
        estimate += (q * probs) @ q.conj().T
    reference, marked = basis.T
    return complex(2 * reference.conj() @ estimate @ marked), banks


def renew(logical, meter, order):
    """Replace the active pair. Discard every output except C, with no filtering."""
    rho = np.kron(np.kron(meter, np.diag([1.0, 0.0])), order)
    out = logical @ rho @ logical.conj().T
    return np.trace(out.reshape(2, 4, 2, 4), axis1=1, axis2=3)


def run():
    bank = json.loads(FLAT.read_bytes())[1]
    x = bank["F1"]
    b = 1 / 32
    ports, basis, bridge, transfer, full = circuit(b)
    relabel = np.eye(8)[:, [0, 1, 4, 5, 2, 3, 6, 7]]
    err = float(np.max(abs(transfer @ bridge + 1j * bridge @ relabel)))
    logical = bridge.conj().T @ full @ bridge
    if err > 1e-12 or np.max(abs(full @ bridge - bridge @ logical)) > 1e-12:
        raise ValueError("Failed to transfer colour or leaked from the logical space")
    controls_out = {}
    for label, f in (
        ("flat", x),
        ("reversed", -x),
        ("order_copied", 0.0),
        ("sharp_even", 1.0),
    ):
        # Real order density models the measured dressed swap moment, at chi=0.
        order = np.array([[1, f], [f, 1]]) / 2
        meter = np.ones((2, 2)) / 2
        rows = []
        for n in range(1, 257):
            meter = renew(logical, meter, order)
            if n in (1, 32, 128, 256):
                z, probs = tomography(meter, basis)
                predicted = complex(cos(b), f * sin(b)) ** n
                if abs(z - predicted) > 2e-11:
                    raise ValueError("Tomography failed to recover the predicted hand")
                rows.append(
                    dict(
                        n=n,
                        probabilities=probs,
                        visibility=abs(z),
                        phase_mod_2pi=atan2(z.imag, z.real),
                        same_pair_phase_mod_2pi=atan2(f * sin(n * b), cos(n * b)),
                    )
                )
        controls_out[label] = rows
    return dict(
        calibration="single-hop flat F1, charge difference four",
        mesh_sha256=sha256(FLAT.read_bytes()).hexdigest(),
        base=bank["base"],
        F1=x,
        contact_exposure=b,
        ports=[0, ports[0], ports[1]],
        extra_angle=ports[2],
        max_transfer_error=err,
        readings=controls_out,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--write", action="store_true", help="replace the local predictions"
    )
    args = parser.parse_args()
    result = json.dumps(run(), indent=2, allow_nan=False) + "\n"
    if args.write:
        (HERE / "readings.json").write_text(result)
    else:
        print(result, end="")
