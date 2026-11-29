"""Measure the freely transported marked clock through complete native seam services."""

import argparse
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
from scipy.spatial.transform import Rotation

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return.instrument import (
    loaded_source,
    mass,
    rest,
    source,
)

HERE = Path(__file__).resolve().parent
EDGES = law.LABELLING
STOPS = (0, 12, 60, 512, 4096)
SEEDS = (203211, 203223)
SHOTS = 2**18
ALLOWANCE = 8192
EPS = math.sqrt(2 * math.log(2 * ALLOWANCE / 0.01) / SHOTS)
ARMS = ("native", "reverse", "parked")


def rotations():
    registered, calibrated = [], []
    conjugate = law.port_vectors()[1]
    s = math.sqrt(2)
    for e in EDGES:
        r = law.seam_kraus(e, s)[1][3:, 3:]
        if np.max(abs(r.imag)) > 3e-14:
            raise ValueError(
                "The registered clock sector no longer rotates in real 3-space"
            )
        registered.append(r.real)
        v, w = conjugate[list(e)]
        angle = -law.THETA * (s * (v + w) / 4 + s * s * np.cross(v, w) / 8)
        calibrated.append(Rotation.from_rotvec(angle).as_matrix())
    return np.array(registered), np.array(calibrated)


def one_offer(turns):
    """Site-indexed qutrit density blocks; draw one public seam independently."""
    op = np.eye(12 * 9)
    identity = np.eye(9)
    for (a, b), r in zip(EDGES, turns, strict=True):
        branch = (identity + np.kron(r, r)) / 4
        for p in (a, b):
            row = slice(9 * p, 9 * p + 9)
            op[row, row] -= identity / len(EDGES)
            for q in (a, b):
                col = slice(9 * q, 9 * q + 9)
                op[row, col] += branch / len(EDGES)
    return op


def panels(rho, axes, rng):
    u, v, other = axes[:, 0], axes[:, 1], axes[:, 2]
    counts, z = [], []
    for phase in (1, -1j):
        basis = np.column_stack(
            ((u + phase * v) / math.sqrt(2), (u - phase * v) / math.sqrt(2), other)
        )
        p = np.diag(basis.conj().T @ rho @ basis).real
        if abs(sum(p) - 1) > 5e-11 or min(p) < -5e-11:
            raise ArithmeticError("Possibly incomplete triplet bank")
        positive = np.clip(p, 0, 1)
        drawn = rng.multinomial(SHOTS, positive / positive.sum())
        counts.append(drawn.tolist())
        z.append((int(drawn[0]) - int(drawn[1])) / SHOTS)
    vis = float(np.linalg.norm(z))
    radius = math.sqrt(2) * EPS
    return {
        "xy_counts": counts,
        "xy": z,
        "visibility": vis,
        "visibility_bounds": [max(0, vis - radius), min(1, vis + radius)],
    }


def traced_history(port, raw, native, calibrated, rng, offers=512):
    """Audit one recovery using site and sign records and an independently constructed frame."""
    starting_port = int(port)
    carried, frame = raw.copy(), np.eye(3)
    events = []
    for tick in range(1, offers + 1):
        k = int(rng.integers(len(EDGES)))
        a, b = EDGES[k]
        if port not in (a, b):
            continue
        sign = int(rng.choice((-1, 1)))
        destination = int(rng.choice((a, b)))
        if sign == -1:
            carried = native[k] @ carried
            frame = calibrated[k] @ frame
        events.append([tick, k, sign, destination])
        port = destination
    restored = frame.T @ carried
    return {
        "source": starting_port,
        "final": port,
        "offers": offers,
        "incident_records": events,
        "maximum_reference_component_error": float(np.max(abs(restored - raw))),
    }


def build():
    excerpt, optical, *_ = loaded_source()
    native, calibrated = rotations()
    if np.max(abs(native - calibrated)) > 3e-13:
        raise ArithmeticError(
            "Independent receiver calibration disagrees with the native stock turn"
        )
    changed = {
        "native": native,
        "reverse": native.transpose(0, 2, 1),
        "parked": np.tile(np.eye(3), (len(EDGES), 1, 1)),
    }
    uniform = np.tile(np.eye(3).reshape(9), 12)
    uniform /= np.linalg.norm(uniform)
    stationary = np.outer(uniform, uniform)
    powers, audit = {}, {}
    for arm, turns in changed.items():
        update = one_offer(turns)
        if np.linalg.norm(update @ uniform - uniform) > 1e-13:
            raise ArithmeticError("The travelling tracial clock is not stationary")
        powers[arm] = {n: np.linalg.matrix_power(update, n) for n in STOPS}
        singular = np.linalg.svd(update - stationary, compute_uv=False)
        audit[arm] = {
            "one_offer_operator_norm_on_traceless_board": float(singular[0]),
            "4096_offers_operator_norm_on_traceless_board": float(
                np.linalg.norm(powers[arm][4096] - stationary, ord=2)
            ),
        }
    labs = {}
    for lab, seed in zip(("A", "B"), SEEDS, strict=True):
        rng = np.random.default_rng(seed)
        banks = {}
        for port in mass.PORTS:
            _, raw, axes, *_ = source(excerpt, port, optical["contrast"])
            rho = np.outer(raw, raw.conj())
            start = np.zeros((12, 3, 3), complex)
            start[port] = rho
            out = {}
            for arm in ARMS:
                for n in STOPS:
                    at_site = (powers[arm][n] @ start.ravel()).reshape(12, 3, 3)
                    out[f"{arm}/{n}"] = panels(at_site.sum(axis=0), axes, rng)
            for n in STOPS:
                # Each terminal analyzer is expressed in its physically calibrated
                # path frame; the path identity makes the terminal probabilities
                # identical on every accepted and every stationary path.
                out[f"tracked/{n}"] = panels(rho, axes, rng)
            out["public_path_check"] = traced_history(
                port, raw, native, calibrated, rng
            )
            banks[int(port)] = out
        labs[lab] = banks
    sources = [
        Path(law.__file__),
        Path(law.carrier.__file__),
        rest.sphere.EXCERPT,
        rest.HERE / "results.json",
        mass.HERE / "results.json",
        HERE.parent / "weighed_return/instrument.py",
        HERE / "PROTOCOL.md",
        Path(__file__),
    ]
    return {
        "schema": "mv.ow03.travelling_hand.v1",
        "seeds": SEEDS,
        "shots_per_quadrature": SHOTS,
        "sha256": {
            str(p.relative_to(HERE.parents[5])): sha256(p.read_bytes()).hexdigest()
            for p in sources
        },
        "stationary_domain": "twelve position-diagonal blocks of a marked, transported qutrit",
        "stops_in_public_offers": STOPS,
        "two_means_each_ternary_order": ["plus", "minus", "other"],
        "family_alpha": 0.01,
        "bound_budget": ALLOWANCE,
        "signed_mean_halfwidth": EPS,
        "simultaneous_visibility_halfwidth": math.sqrt(2) * EPS,
        "numeric_norm_audit": audit,
        "labs": labs,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    receipt = HERE / "results.json"
    new = json.loads(json.dumps(build()))
    if args.check:
        if json.loads(receipt.read_text()) != new:
            raise SystemExit("The travelling clock records differ")
        print(
            "Reproduced all four source hands, rotations, public path checks and controls."
        )
    else:
        receipt.write_text(json.dumps(new, indent=1) + "\n")
