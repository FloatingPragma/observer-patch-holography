"""Independently audit the signed-history window from the three frozen public inputs."""

import argparse
from hashlib import sha256
import json
from math import asin, expm1, log, log1p, pi, sqrt
from pathlib import Path

import numpy as np


BOARD = "model/candidate_laws/interval_echo/openwave/review_packets/row_04/FEDERATION_LEVEL0.npz"
ARCHIVE = "model/candidate_laws/interval_echo/openwave"
INPUTS = {
    BOARD: "99870398e3d516f899c600e9bf25ba53c7f513142ba8facbe1cedd94b23f915b",
    f"{ARCHIVE}/row_30_selective/analyzers.json": "bca73380e3f4960b8b4aa1268023573845e9f40463c8545af35ed550e7f17a69",
    f"{ARCHIVE}/row_04_spectral/clock.json": "0259cd71489f34564d6ef4e2edb91b8f420de947911ebfe35ec733f7336a398d",
}
WORDS, CLOCK = list(INPUTS)[1:]
HISTORIES = {
    14: ((0, 5, 9), (0, 5, 11)),
    15: ((0, 1, 5, 9), (0, 1, 5, 11)),
}
WAITS = (0, 1, 7, 37, 150, 2000, 4096, 65536)
TOLERANCE = 2e-10


def graph(root):
    with np.load(root / BOARD, allow_pickle=False) as board:
        edges = [tuple(sorted(int(port) for port in edge)) for edge in board["edges"]]
        nports = len(board["degree"])
    adjacency = [set() for _ in range(nports)]
    for a, b in edges:
        adjacency[a].add(b)
        adjacency[b].add(a)
    paths = [(0,)]
    for p in paths:
        paths.extend(p + (j,) for j in sorted(adjacency[p[-1]]) if j > p[-1])
    index = {path: slot for slot, path in enumerate(paths)}
    ports = np.array([p[-1] for p in paths])
    matrix = np.diag([2 * (6 - len(adjacency[port])) for port in ports])
    for path in paths[1:]:
        parent, child = index[path[:-1]], index[path]
        matrix[parent, child] = matrix[child, parent] = -1
        matrix[parent, parent] -= 1
        matrix[child, child] -= 1
    rays = {}
    for col, tips in HISTORIES.items():
        d = np.zeros(len(paths), dtype=int)
        d[index[tips[0]]], d[index[tips[1]]] = 1, -1
        np.testing.assert_array_equal(matrix @ d, d)
        rays[col] = d / sqrt(2)
    return matrix, ports, rays, len(edges) + 1


def calibrate(counts, clock):
    times = clock["appointments"]
    n = clock["shots_per_appointment"]
    if len(times) != len(counts) or any(type(k) is not int or not 0 <= k <= n for k in counts):
        raise ValueError("Malformed clock record")
    pad = sqrt(log(200 * len(times) * len(clock["runs"])) / (2 * n)) + 5.1e-14
    lower, upper = 0.0, 128.0
    for t, k in zip(times, counts, strict=True):
        if t * upper > pi:
            return None
        measured = k / n
        lower = max(lower, 2 * asin(sqrt(max(0.0, measured - pad))) / t)
        upper = min(upper, 2 * asin(sqrt(min(1.0, measured + pad))) / t)
        if lower > upper:
            return None
        if 8 * k > n:
            center = 2 * asin(sqrt(measured)) / t
            return min(upper, max(lower, center))
    return None


def spectral(matrix):
    w, v = np.linalg.eigh(matrix)
    np.testing.assert_allclose(matrix @ v, v * w, atol=2e-13, rtol=0)
    np.testing.assert_allclose(v.T @ v, np.eye(len(matrix)), atol=2e-13, rtol=0)
    return w, v


def propagate(system, v, t):
    eigenvalues, eigenvectors = system
    return eigenvectors @ (np.exp(-1j * t * eigenvalues) * (eigenvectors.T @ v))


def launch(words, col, scale, system, ports):
    psi = np.eye(len(ports), dtype=complex)[0]
    for layer in words["pulses"][col]["angles"]:
        psi = propagate(system, psi, 4 * words["step"] * scale)
        for port, phi in zip(words["ports"], layer, strict=True):
            psi[ports == port] *= np.exp(-1j * phi * scale)
    return psi


def probabilities(psi, ray, ports, commissioned):
    reflected = psi.copy()
    reflected[ports == 11] *= -1
    weight = commissioned * float(abs(ray @ psi) ** 2)
    p9, p11 = [
        commissioned * float(np.linalg.norm(psi[ports == p]) ** 2) for p in (9, 11)
    ]
    return {
        "signed_weight": weight,
        "port_9": p9,
        "port_11": p11,
        "two_tips": p9 + p11,
        "phase_flipped_read_weight": commissioned * float(abs(ray @ reflected) ** 2),
    }


def run(root):
    for relative, expected in INPUTS.items():
        if sha256((root / relative).read_bytes()).hexdigest() != expected:
            raise ValueError(f"Input digest mismatch: {relative}")
    matrix, ports, rays, operations = graph(root)
    if len(ports) != 32 or operations != 631 or (ports == 9).sum() != 6:
        raise ArithmeticError("Unexpected native history or commissioning count")
    nominal = spectral(matrix)
    altered = spectral(matrix - 2 * np.diag(ports == 9))
    clock = json.loads((root / CLOCK).read_bytes())
    words = json.loads((root / WORDS).read_bytes())
    failed = -expm1(operations * log1p(-2.0**-96))
    commissioned = 1 - failed
    rows = []
    unresolved = []
    for run in clock["runs"]:
        strength = run["strength_in_simulator"]
        magnitude = calibrate(run["counts"], clock)
        if magnitude is None:
            unresolved.append(strength)
            continue
        for col, ray in rays.items():
            prep = launch(words, col, strength / magnitude, nominal, ports)
            original = probabilities(prep, ray, ports, commissioned)
            if original["signed_weight"] < 0.98:
                raise ArithmeticError("A launch fell below the signed-weight gate")
            for wait in WAITS:
                scale = strength * wait / 2
                native = probabilities(propagate(nominal, prep, scale), ray, ports, commissioned)
                changed = probabilities(propagate(altered, prep, scale), ray, ports, commissioned)
                if (abs(native["signed_weight"] - original["signed_weight"]) > TOLERANCE
                        or native["two_tips"] < native["signed_weight"] - TOLERANCE):
                    raise ArithmeticError("The independent native return check failed")
                if wait == 0 and any(abs(changed[key] - value) > TOLERANCE
                                     for key, value in native.items()):
                    raise ArithmeticError("Changed-flight control disagrees at launch")
                if wait == 37 and max(changed["signed_weight"], changed["two_tips"]) >= 0.98:
                    raise ArithmeticError("Changed-flight control did not discriminate")
                rows.append({"strength": strength, "column": col, "exposure": wait,
                             "native": native, "reference_removed": changed})
    if unresolved != [0] or len(rows) != 32 * len(WAITS):
        raise ArithmeticError("Missing or substituted launch")
    summary = {}
    for wait in WAITS:
        cases = [row for row in rows if row["exposure"] == wait]
        summary[str(wait)] = {}
        for key in ("signed_weight", "port_9", "port_11", "two_tips"):
            summary[str(wait)][key] = {
                arm: [round(min(row[arm][key] for row in cases), 12),
                      round(max(row[arm][key] for row in cases), 12)]
                for arm in ("native", "reference_removed")
            }
    return {
        "classification": "independent calculated observer outcome laws of previously known sources",
        "proof": "both integer leaf differences satisfy M d = d, with separately checked native E = P_d/8",
        "unresolved_strengths": unresolved,
        "resolved_launched_trials": 32,
        "waits": list(WAITS),
        "commissioning_exhaustion_per_original": failed,
        "summary": summary,
        "maximum_phase_flipped_read_weight_native": round(
            max(row["native"]["phase_flipped_read_weight"] for row in rows), 12
        ),
        "records": rows,
    }


def compare(actual, saved, field="late window"):
    if isinstance(actual, float) and isinstance(saved, float):
        if abs(actual - saved) > TOLERANCE:
            raise ArithmeticError(f"Archived probability differs at {field}")
        return
    if type(actual) is not type(saved):
        raise ArithmeticError(f"Archived type differs at {field}")
    if isinstance(actual, dict) and actual.keys() == saved.keys():
        for key, value in actual.items():
            compare(value, saved[key], f"{field}.{key}")
        return
    if isinstance(actual, list) and len(actual) == len(saved):
        for i, (a, b) in enumerate(zip(actual, saved, strict=True)):
            compare(a, b, f"{field}[{i}]")
        return
    if actual != saved:
        raise ArithmeticError(f"Archived record differs at {field}")


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("source", type=Path)
    cli.add_argument("--record", type=Path)
    cli.add_argument("--check", type=Path)
    args = cli.parse_args()
    data = run(args.source)
    if args.record and args.check:
        cli.error("Choose one of --record and --check")
    if args.record:
        with args.record.open("x") as output:
            json.dump(data, output, separators=(",", ":"), allow_nan=False)
            output.write("\n")
    if args.check:
        compare(data, json.loads(args.check.read_bytes()))
    print(json.dumps({k: v for k, v in data.items() if k != "records"}, indent=2))


if __name__ == "__main__":
    main()
