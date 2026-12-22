"""Test the prepared current attachment on the same six cold optical arrivals."""

import argparse
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np
from scipy.linalg import block_diag, expm

from model.candidate_laws.mamenas_visser import candidate as law

from ..charged_address_doublet.__main__ import clean, close
from ..closed_return.__main__ import enroll
from ..cold_optical_carrier_phase.__main__ import OUT as COLD_RECEIPT
from ..cold_optical_carrier_phase.__main__ import ramsey, scalar_carrier
from ..collective_transverse_receiver.__main__ import EMITTERS, PICKUPS, lane
from ..photon_routes_held import DESIGN
from ..ranged_optical_steps.__main__ import extended_paths
from ..retained_optical_arrival.__main__ import apparatus, operators
from ..vertex_or_transient.__main__ import verify
from ...collective_port_current import address_response, real_rank
from ...current_matter_readout import coordinates, isolated_basis


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "receipt.json"
SEEDS = (483749, 483757)
ANGLE = np.pi/2


def turn_attachment(port):
    """Use the first two incident seams at the same predeclared posting strength."""
    seams = [edge for edge in law.LABELLING if port in edge][:2]
    axes = []
    constraints = []
    rows = []
    for seam in seams:
        full = sum(operators(*seam, 2))
        clear_turn, marked_turn = full[:3, :3], full[3:, 3:]
        clear, _ = np.linalg.eig(clear_turn)
        marked, vectors = np.linalg.eig(marked_turn)
        marked_fixed = np.argmin(abs(marked-1))
        e = vectors[:, marked_fixed]
        axis = e*np.exp(-1j*np.angle(e[np.argmax(abs(e))]))
        close(axis.imag, 0)
        axes.append(axis.real)
        gap = min(abs(a-b) for a in clear if abs(a-1) > .1 for b in marked)
        assert gap > .53745
        constraints.append(np.kron(clear_turn.T, np.eye(6))-np.kron(np.eye(3), full))
        rows.append({"seam": seam, "calibration_negative_count": 2,
                     "minimum_clear_nonaxial_to_marked_eigenvalue_distance": gap})
    axis_cross = np.linalg.norm(np.cross(*axes))
    assert axis_cross > .8796
    singular = np.linalg.svd(np.vstack(constraints), compute_uv=False)
    assert singular[-2] > .1
    close(singular[-1], 0)
    embed = np.eye(6)[:, :3]
    close(np.vstack(constraints) @ embed.T.ravel(), 0)
    return {"turns": rows, "cross_product_of_marked_axes": axis_cross,
            "smallest_nonzero_intertwiner_singular_value": singular[-2]}


def current_basis():
    odd, _, projectors, _ = address_response()
    currents = odd + np.array([block_diag(1j*p, np.zeros((3, 3))) for p in projectors])
    assert real_rank(currents) == 12
    brackets = np.array([a@b-b@a for a, b in combinations(currents, 2)])
    colour = isolated_basis(brackets, slice(0, 3)) / np.sqrt(2)
    weak = isolated_basis(brackets, slice(3, 6))[0]
    weak = weak/np.linalg.norm(weak, ord=2)
    center = currents.sum(axis=0)/(4j)
    close(center, np.diag([1, 1, 1, 0, 0, 0]))
    return colour, block_diag(np.zeros((3, 3)), weak), center


def check_transition(ground, hot, colour, weak, center):
    coherence = np.outer(hot, ground.conj())
    close(np.trace(coherence), 0)
    colour_actions = [block_diag(h, np.zeros((3, 3))) for h in colour]
    transforms = [T @ coherence-coherence @ T for T in colour_actions]
    casimir = sum(T@change-change@T for T, change in zip(colour_actions, transforms, strict=True))
    close(casimir, 3*coherence)
    for neutral in (weak, center):
        close(neutral @ coherence-coherence @ neutral, 0)


def colour_pulse(ground, hot, colour, weak, center):
    colour_phase = np.outer(ground[:3], ground[:3].conj())-np.eye(3)/3
    chart = coordinates(colour).T
    target = coordinates([colour_phase]).ravel()
    coefficients = np.linalg.lstsq(chart, target, rcond=1e-10)[0]
    close(chart @ coefficients, target)
    generator = block_diag(colour_phase, np.zeros((3, 3)))
    settings = [(label, matrix) for label, matrix in (
        ("same_source_no_pulse", np.eye(6)),
        ("neutral_plus", expm(1j*ANGLE*(center+weak))),
        ("neutral_minus", expm(1j*ANGLE*(center-weak))),
        ("colour_forward", expm(1j*ANGLE*generator)),
        ("colour_inverse", expm(-1j*ANGLE*generator)),
    )]
    output = {}
    for label, pulse in settings:
        phases = []
        for vector in (ground, hot):
            phase = np.vdot(vector, pulse@vector)
            close(pulse@vector, phase*vector)
            close(abs(phase), 1)
            phases.append(phase)
        output[label] = phases[1]*phases[0].conjugate()
    close(list(output.values()), [1, 1, 1, -1j, 1j])
    calibration = (ground+np.eye(6)[3])/np.sqrt(2)
    center_answer = np.vdot(calibration, expm(1j*ANGLE*center)@calibration)
    close(center_answer, (.5+.5j))
    return output, coefficients


def collective_vacuum(colour):
    """Compare the actual product cold reference under a fixed common tensor lift."""
    axes, _ = law.port_vectors()
    opposite = np.argmax(np.all(axes[:, None] == -axes[None, :], axis=2), axis=1)
    modes = [lane(p, q, opposite)[0][:3] for p, q in zip(EMITTERS, PICKUPS, strict=True)]
    ground = [value[:, 0] for value in modes]
    hot = modes[0][:, 1]
    drive = np.outer(hot, ground[0].conj())+np.outer(ground[0], hot.conj())
    chart = coordinates(colour).T
    target = coordinates([drive]).ravel()
    coefficients = np.linalg.lstsq(chart, target, rcond=1e-10)[0]
    close(chart @ coefficients, target)
    identity = np.eye(3)
    common = (np.kron(np.kron(drive, identity), identity)
              + np.kron(np.kron(identity, drive), identity)
              + np.kron(np.kron(identity, identity), drive))
    cold = np.kron(np.kron(*ground[:2]), ground[2])
    offset = np.vdot(cold, common@cold).real
    derivative = (common-offset*np.eye(27)) @ cold
    variance = np.vdot(derivative, derivative).real
    local_variances = [np.linalg.norm(drive@stock)**2-abs(np.vdot(stock, drive@stock))**2 for stock in ground]
    close(local_variances[0], 1)
    close(variance, sum(local_variances))
    close(np.vdot(cold, derivative), 0)
    close(np.vdot(cold, common@derivative), variance)
    assert variance >= .999999 and all(v > -1e-10 for v in local_variances)
    return {"emitter_ports": EMITTERS, "pickup_ports": PICKUPS,
            "traceless_colour_coefficients": coefficients,
            "three_cold_factor_variances": local_variances, "collective_cold_variance": variance,
            "cold_read_on_orthogonal_probe": 0, "cold_read_on_turned_orthogonal_probe": variance}


def run():
    topology, *_ = enroll()
    raw = COLD_RECEIPT.read_bytes()
    source = json.loads(gzip.decompress(raw))
    assert sha256(DESIGN.read_bytes()).hexdigest() == source["held_design_sha256"]
    assert source["archive_sign_bits_checked"] == 29760 and source["archive_terminal_bits_checked"] == 2880
    paths = [path for _, path in extended_paths(topology)]
    assert len(paths) == len(source["routes"]) == 6
    owners = topology["enrolled_owners"]
    colour, weak, center = current_basis()
    rngs = [np.random.default_rng(seed) for seed in SEEDS]
    measured = []
    for path, prior in zip(paths, source["routes"], strict=True):
        labels = [[owners[i]["row"], p] for i, p in path]
        assert labels == prior["ports"]
        assert all((owners[i]["sector_word"] >> p) & 1 == 0 for i, p in path)
        modes, levels, _ = apparatus(path[:4])
        for hot in modes[:, 1:].T:
            check_transition(modes[:, 0], hot, colour, weak, center)
        terminal = scalar_carrier(path, modes, 4, 0)
        phases, coefficients = colour_pulse(modes[:, 0], modes[:, 1], colour, weak, center)
        prep = np.array(prior["preparation_by_opening"])
        assert len(prep) == 16
        outcome = {name: [ramsey(terminal, prep, phase, rng) for rng in rngs] for name, phase in phases.items()}
        for name in ("colour_forward", "colour_inverse"):
            for bank in outcome[name]:
                assert abs(bank["phase"])-bank["simultaneous_phase_radius_99"] > 1.45
        measured.append({"path": labels, "cold_reference_gap": levels[1],
                         "current_attachment": turn_attachment(path[-1][1]),
                         "traceless_colour_coefficients": coefficients,
                         "cold_to_hot_colour_casimirs": [3, 3],
                         "same_receiver_phase": outcome})
    return clean({"source_cold_receipt_sha256": sha256(raw).hexdigest(),
                  "formation_capture_sign_and_terminal_checks": [29760, 2880], "bank_seeds": SEEDS,
                  "postarrival_pulse_angle": ANGLE, "held_receiver_routes": measured,
                  "fixed_tensor_lift_on_collective_cold_reference": collective_vacuum(colour)})


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    result = run()
    if args.write:
        RECEIPT.write_text(json.dumps(result, separators=(",", ":"), allow_nan=False) + "\n")
    else:
        verify(json.loads(RECEIPT.read_bytes()), result)
    print("Verified the held cold phases against the prepared neutral and colour current directions.")
