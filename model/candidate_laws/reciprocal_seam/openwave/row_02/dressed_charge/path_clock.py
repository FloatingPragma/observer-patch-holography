"""Predict a third return from the charged path and the three c4 face modes."""

import argparse
from fractions import Fraction
from hashlib import sha256
import json
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq
from scipy.special import ndtr

from ..electron_weighing.free_scale import flight


HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "path_clock.json"
WORDS_SHA256 = "90b8d9bbff8dae99c60afd1bddc31b5eb91e4126d5193d27a011cf6ed4e61ea4"
H = 1 / 3  # c4 field step
KAPPA = 18
DWELL = 1 / 3  # separate commissioned neutral-dimer exposure per record
HOME = 2


def checked(path, digest):
    raw = path.read_bytes().replace(b"\r\n", b"\n")
    if sha256(raw).hexdigest() != digest:
        raise ValueError(f"Changed input {path.name}")
    return json.loads(raw)


def source():
    w = checked(flight.HERE / "words.json", WORDS_SHA256)
    chart = checked(HERE.parents[1] / "row_30/collective-wiring.json", w["wiring_sha256"])
    manifest = checked(HERE.parents[2] / "runs/level202-r7904/manifest.json", w["manifest_sha256"])
    if manifest["run"] != w["run"] or any(flight.instruments(w)["balanced"]):
        raise ValueError("Requires the balanced six-address booking")
    boundary = np.zeros((len(w["edges"]), len(chart["faces"])))
    for k, face in enumerate(chart["faces"]):
        if len(face) != 6:
            raise ValueError("Expected unit-area hexagons")
        for i, j in zip(face, face[1:] + face[:1], strict=True):
            boundary[w["edges"].index(sorted([i, j])), k] = 1 if i < j else -1
    fields = np.array([[float(Fraction(x)) for x in word["field"]]
                       for word in w["balanced"]["words"]])
    return w, boundary, fields


def axes(boundary):
    lam, modes = np.linalg.eigh(boundary.T @ boundary)
    if np.min(lam) <= 0 or H**2 * np.max(lam) >= 4:
        raise ValueError("Requires independent stable face columns")
    theta = 2 * np.arcsin(H * np.sqrt(lam) / 2)
    return boundary @ modes / np.sqrt(lam), theta, np.sin(theta) / H


def side_meter(w, boundary, fields):
    """Conditional on the final address in the one-record bank, read a disjoint seam."""
    seam = [1557806857, 1557806859]
    i = w["edges"].index(seam)
    mean = fields[:, i] - H**2 * fields @ boundary @ boundary[i]
    axis, theta, omega = axes(boundary)
    lam = (2 * np.sin(theta/2) / H)**2
    variance = KAPPA/2 * (axis[i]**2 @ (lam/omega))
    return dict(owners=seam, variance=round(float(variance), 11),
                mean_by_address=np.round(mean, 11).tolist(),
                positive_probability_by_address=np.round(ndtr(mean/np.sqrt(variance)), 11).tolist())


def path_field(boundary, fields, records):
    """Gram matrix of the residual fields after every address history.

    At a fixed final address the last exchange's field translation is common.
    Remove it and use the frame in which exchanging the tag leaves the
    oscillator coordinates unchanged. Only the intervening field steps enter.
    """
    axis, theta, omega = axes(boundary)
    transverse = fields @ axis
    longitudinal = fields - transverse @ axis.T
    a = transverse / np.sqrt(2 * KAPPA * omega)
    energy = np.sum(longitudinal**2, axis=1) / (2 * KAPPA)
    z = np.zeros((1, len(theta)), complex)
    phase = np.zeros(1)
    for _ in range(records):
        # Apply D(-a) R D(a) to each previous coherent vector for each address.
        turned = (z[:, None, :] + a) * np.exp(-1j * theta)
        weyl = np.sum(a * (turned.imag - z[:, None, :].imag), axis=2)
        phase = (phase[:, None] + weyl - H * energy).ravel()
        z = (turned - a).reshape(-1, len(theta))
    norm = np.sum(abs(z)**2, axis=1)
    inner = z.conj() @ z.T
    return np.exp(inner - (norm[:, None] + norm) / 2 + 1j * (phase - phase[:, None]))


def arrivals(step, gram, rounds):
    """Sum amplitudes over all unobserved visits, then read the last address."""
    paths = step[:, HOME, None]
    for _ in range(rounds - 1):
        paths = (step[:, None, :] * paths.T).reshape(len(step), -1)
    return np.einsum("zi,ij,zj->z", paths.conj(), gram, paths).real


def apparent_mass(stayed, rounds):
    """Infer the constant exchange mass on the first monotone return branch."""
    elapsed = rounds * DWELL
    angle = brentq(lambda x: flight.free_return(6, HOME, x) - stayed, 0, np.pi / 2)
    return elapsed / angle


def scenario(rate, first, second):
    step = expm(-1j * DWELL * flight.generator([0] * 6, rate))
    one = abs(step[:, HOME])**2
    two = arrivals(step, first, 2)
    three = arrivals(step, second, 3)
    reset = arrivals(step, np.kron(first, first), 3)
    bare = abs((step @ step)[:, HOME])**2
    return dict(
        charged_gain=rate,
        probabilities={key: np.round(value, 11).tolist() for key, value in (
            ("one", one), ("two", two), ("two_field_parked", bare),
            ("three", three), ("three_reset_between_rounds", reset))},
        one_record_inertia=round(apparent_mass(one[HOME], 1), 10),
        two_record_apparent_inertia_if_field_parked=round(apparent_mass(two[HOME], 2), 10),
        third_record_reset_total_variation=round(float(abs(three-reset).sum()/2), 11),
    )


def report():
    w, boundary, fields = source()
    first = path_field(boundary, fields, 1)
    second = path_field(boundary, fields, 2)
    return dict(
        run=w["run"], manifest_sha256=w["manifest_sha256"], words_sha256=WORDS_SHA256,
        source_owners=w["source_owners"], replica_birth_rank_address=w["replica_birth_rank_address"],
        path=w["path"], launch=w["path"][HOME], herald_probabilities=[.25] * 4,
        acquisition="Calculated terminal probabilities on commissioned replicas.",
        field_step="1/3", neutral_dwell="1/3", kappa=KAPPA,
        neutral_dimer_transfer=round(float(np.sin(DWELL/2)**2), 11),
        face_gram=(boundary.T @ boundary).astype(int).tolist(),
        first_record_side_meter=side_meter(w, boundary, fields),
        two_record_visibility=np.round(abs(first), 11).tolist(),
        printed=scenario(1., first, second),
        half_charged_gain=scenario(.5, first, second),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--write", action="store_true")
    mode.add_argument("--verify", action="store_true")
    text = json.dumps(report(), indent=2, allow_nan=False) + "\n"
    if parser.parse_args().write:
        RECEIPT.write_text(text, encoding="utf-8", newline="\n")
    elif text != RECEIPT.read_text(encoding="utf-8"):
        raise ValueError("Path clock replay differs")
