"""Centroid and polarization impulses for a connected packet and the opened tree."""

import argparse
import json
from fractions import Fraction as Q
from math import isclose, isfinite, pi, sqrt
from pathlib import Path

import numpy as np

from ....experiments.star_source.chart import infinite
from ...free_attraction.dipole import release
from .carrier import A, MODES, action, geometry, launch, require, ritz_data, sites10

HERE = Path(__file__).resolve().parent
ANG = np.asarray(MODES, float).T / np.sqrt([2, 6])
TEN = sites10()
DATA = ritz_data(MODES[0])
LAM = DATA["lam"]
NORM = DATA["normalization_sq"]
BETA = LAM / (2 * NORM)


def prepare():
    # Orthogonal Ritz preparations of the same law. Every subsequent hop is open.
    vectors = []
    for col in ANG.T:
        seed = launch(A, col)
        tail = action(seed, 0)
        vectors.append(
            seed | {a: -LAM * v / 18 for a, v in tail.items() if a not in seed}
        )
    keys = sorted(set().union(*vectors))
    modes = np.array([[v.get(k, 0) for v in vectors] for k in keys]) / sqrt(NORM)
    h = np.zeros((len(keys), len(keys)))
    for i, state in enumerate(keys):
        for j, val in action({state: 1}, 0).items():
            if j in keys:
                h[keys.index(j), i] = val / 18
    require(
        np.allclose(h, h.T) and np.allclose(modes.T @ modes, np.eye(2)), "Phase basis"
    )
    require(
        np.allclose(modes.T @ h @ modes, DATA["ritz_energy"] * np.eye(2)), "Ritz energy"
    )
    occupancy = np.zeros((len(keys), 10))
    charge = np.zeros_like(occupancy)
    for i, (sites, _) in enumerate(keys):
        for j, t in enumerate(sites):
            occupancy[i, TEN.index(t)] = 1
            charge[i, TEN.index(t)] = -3 if j == 0 else 1
    return modes, h, occupancy, charge


def gain(phi):
    out = np.zeros((2, 2))
    entries = phi - phi[0]
    for i, row in enumerate(ANG[1:]):
        steps = entries[4 + 2 * i : 6 + 2 * i] - entries[i + 1]
        out += (np.eye(2) - 4 * np.outer(row, row)) * (
            entries[i + 1] + LAM**2 * sum(steps) / (4 * NORM)
        )
    return out


def reduced(pos, phi, rho):
    # Endpoints of the six occupied-to-empty exchanges. Internal colour
    # permutations keep all positions and charges unchanged.
    K = np.zeros((4, 4))
    response = np.zeros(4)
    for i, row in enumerate(ANG[1:]):
        p = row @ rho @ row
        mean = 1 - 4 * p
        square = 1 + 8 * p
        for j in (4 + 2 * i, 5 + 2 * i):
            D = pos[j] - pos[i + 1]
            work = phi[j] - phi[i + 1]
            K += BETA * np.kron(
                [[1 / 16, mean / 4], [mean / 4, square]], np.outer(D, D)
            )
            response -= BETA * work * np.r_[mean * D / 4, square * D]
    return K, response


def direct(packet, pos, phi, rho):
    # Independent phase and force differences on every occupied pair of
    # amplitudes. The added diagonal work cannot create an outside amplitude.
    modes, h, occupancy, charge = packet
    x = np.column_stack((occupancy @ pos / 4, charge @ pos))
    w = charge @ phi
    density = modes @ rho @ modes.T
    contrast = x[:, None, :] - x[None, :, :]
    phase = -h * density
    K = np.einsum("ij,ija,ijb->ab", phase, contrast, contrast)
    response = -np.einsum("ij,ija,ij->a", phase, contrast, w[:, None] - w[None, :])
    return K, response


def reading(packet, pos, phi, selection):
    modes, _, _, charge = packet
    work = gain(phi)
    require(
        np.max(abs(work - modes.T @ ((charge @ phi)[:, None] * modes))) < 1e-12,
        "Projected gain mismatch",
    )
    energies, basis = np.linalg.eigh(work)
    if isinstance(selection, str):
        require(energies[1] - energies[0] > 1e-12, "Unresolved splitting")
        j = {"lower": 0, "upper": 1, "unread": 0}[selection]
        rho = (
            np.eye(2) / 2
            if selection == "unread"
            else np.outer(basis[:, j], basis[:, j])
        )
    else:
        rho = np.diag([1 - selection, selection])
    K, rsp = direct(packet, pos, phi, rho)
    K2, rsp2 = reduced(pos, phi, rho)
    require(
        np.max(abs(K - K2)) < 1e-12 and np.max(abs(rsp - rsp2)) < 1e-12,
        "Impulse mismatch",
    )
    require(min(np.linalg.eigvalsh(K)) > 0, "Indefinite inertia")
    projection = K[:2, 2:] @ np.linalg.inv(K[2:, 2:])
    B = np.hstack((np.eye(2), -projection))
    require(np.linalg.norm(B @ K[:, 2:]) < 1e-12, "Uncancelled uniform field")
    return dict(
        raw=float(rsp[0]),
        inward=float((B @ rsp)[0]),
        side=float((B @ rsp)[1]),
        projection=float(projection[0, 0]),
        centroid=float(K[0, 0]),
        corrected=float((B @ K @ B.T)[0, 0]),
    )


def tree_blank():
    """Moments at release of the upper-medium doublet from ten owners."""
    tags, f, _, _ = release.swaps(4)
    h = release.material(4, np.zeros(9)).toarray()
    energy, modes = np.linalg.eigh(h)
    require(
        energy[4] - energy[3] > 1e-3
        and energy[6] - energy[5] > 1e-3
        and energy[5] - energy[4] < 1e-12,
        "Upper tree doublet",
    )
    v = modes[:, 4:6]
    xy = release.POSITIONS
    N = np.sum(tags[:, 4:] != 4, axis=1)
    R = v.T @ (N[:, None] * v) / 2
    require(np.linalg.norm(R - R[0, 0] * np.eye(2)) < 1e-10, "Unequal outward response")
    variance = v.T @ ((N[:, None] ** 2) * v) / 4 - R @ R
    # Each tip has two outward moves. The new electric increment uniquely
    # identifies its edge even if the outer destination is shared.
    drift = []
    for axis in range(2):
        X = (tags != 4) @ xy[:, axis, None] / 4
        diff = h @ (X * v) - X * (h @ v)
        term = -(N[:, None] * v).T @ diff / 2
        directions = xy[4:] - np.repeat(xy[1:4], 2, axis=0)
        outward = (tags[:, 4:] != 4) @ directions[:, axis] / 8
        acceleration = term + term.T + v.T @ (outward[:, None] * v)
        drift.append(np.linalg.eigvalsh(acceleration).tolist())
    # A nonconstant electric control. Diagonal edge terms and the openings
    # cancel against a blank at the same polarization.
    w = f @ np.arange(1, 10) / 9

    def acceleration(shift):
        W = shift[:, None]
        Hv = h @ v + W * v
        return (
            2 * Hv.T @ (X * Hv)
            - v.T @ (X * (h @ Hv + W * Hv))
            - (X * (h @ Hv + W * Hv)).T @ v
        )

    closed = acceleration(w) - acceleration(np.zeros_like(w))
    opened = acceleration(w + N) - acceleration(N)
    require(
        np.max(abs(closed)) > 1e-5 and np.max(abs(opened - closed)) < 1e-10,
        "Blank subtraction failed",
    )
    return dict(
        level=energy[4],
        squared_leakage=R[0, 0],
        whole_variance=R[0, 0] + variance[0, 0],
        drift=drift,
        diagonal_control=np.linalg.eigvalsh(opened).tolist(),
    )


def harmonic(packet):
    pos = release.POSITIONS
    x, y = pos.T
    out = []
    for j in range(2):
        uniform = reading(packet, pos, x, j)
        bend = reading(packet, pos, x * x - y * y, j)
        require(abs(uniform["inward"]) < 1e-12, "Uniform response")
        exact = (-Q(27, 13), 3)[j]
        require(abs(4 * bend["inward"] / BETA - exact) < 1e-11, "Wrong curvature")
        require(
            abs(bend["projection"] - (-Q(1, 26), 0)[j]) < 1e-11, "Wrong electric scale"
        )
        require(
            abs(bend["corrected"] / BETA - (Q(35, 208), Q(3, 16))[j]) < 1e-11,
            "Corrected kinetic curvature",
        )
        out.append(dict(uniform_raw=uniform["raw"], bending=bend))
    return out


def regular(packet):
    rows = []
    edges = release.EDGES
    for row in infinite():
        r = row["radius"]
        pos = np.column_stack([row["inward"], row["transverse"]])
        phi = np.zeros(10)
        for (a, b), field in zip(edges, row["flux"], strict=True):
            phi[b] = phi[a] - field / 9
        readings = []
        for sign in (1, -1):
            low, high, blank = [
                reading(packet, pos, sign * phi, t)
                for t in ("lower", "upper", "unread")
            ]
            readings.append(
                dict(
                    sign=sign,
                    lower=low["inward"],
                    raw=low["raw"],
                    side=low["side"],
                    upper=high["inward"],
                    unread=blank["inward"],
                )
            )
        require(
            abs(sum(x["unread"] for x in readings)) < 1e-12, "Unread field response"
        )
        rows.append(dict(radius=r, records=readings))
    return rows


def survey():
    packet = prepare()
    return dict(
        carrier=geometry(),
        bulk=tree_blank(),
        axis=harmonic(packet),
        regular=regular(packet),
        leading=BETA * (33 / 13) / (144 * pi),
    )


def stable(obj):
    if isinstance(obj, dict):
        return {k: stable(v) for k, v in obj.items()}
    if isinstance(obj, list):
        return [stable(v) for v in obj]
    if isinstance(obj, float):
        require(isfinite(obj), "Nonfinite measured value")
        return float(f"{obj:.8g}") if abs(obj) > 1e-14 else 0.0
    return obj


def matches(observed, saved):
    """Keep integer and rational receipts exact across numerical backends."""
    if type(observed) is not type(saved):
        return False
    if isinstance(saved, dict):
        return observed.keys() == saved.keys() and all(
            matches(observed[k], v) for k, v in saved.items()
        )
    if isinstance(saved, list):
        return len(observed) == len(saved) and all(
            matches(a, b) for a, b in zip(observed, saved, strict=True)
        )
    if isinstance(saved, float):
        return isclose(observed, saved, rel_tol=2e-7, abs_tol=1e-13)
    return observed == saved


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("--record", action="store_true")
    args = cli.parse_args()
    target = HERE / "measurements.json"
    encoded = json.dumps(stable(survey()), indent=2, sort_keys=True, default=str) + "\n"
    if args.record:
        with target.open("x", encoding="utf-8") as stream:
            stream.write(encoded)
    elif not matches(json.loads(encoded), json.loads(target.read_bytes())):
        raise SystemExit("Different transport measurements")
    print("Checked star moments, leakage, kinetic comparison and signed responses.")


if __name__ == "__main__":
    main()
