"""Stopped two-port work measurements and finite drive-store comparisons."""

import argparse
import gzip
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser.openwave.row_02.common_receiver import (
    __main__ as previous,
)
from model.candidate_laws.mamenas_visser.openwave.row_02.common_receiver import capacity
from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return.instrument import (
    loaded_source,
    mass,
    rest,
    source,
)
from model.candidate_laws.mamenas_visser.openwave.row_04.independent_release.flight import (
    is_active,
)

from . import headline


HERE = Path(__file__).resolve().parent
COLD, AXIAL, UPPER = np.eye(3, dtype=complex)
LEVEL = np.diag([0.0, 1.0, 2.0])
PAIRS = tuple(combinations(range(3), 2))
SEEDS = (729241, 729242)
CAL_SHOTS, WORK_SHOTS, CHECK_SHOTS = 2**27, 2**24, 2**22


def encoded(obj):
    return (
        json.dumps(obj, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n"
    ).encode()


def sample(rng, probabilities, shots):
    flat = np.asarray(probabilities, dtype=float).ravel()
    if flat.min() < -2e-11 or abs(flat.sum() - 1) > 3e-10:
        raise ArithmeticError(f"Invalid outcome law {flat.min()}, {flat.sum()}")
    stable = np.maximum(0, flat.round(13))
    return rng.multinomial(shots, stable / stable.sum())


def pilots():
    fixed = {str(n): ray for n, ray in enumerate(np.eye(3, dtype=complex))}
    for i, j in PAIRS:
        for name, phase in (("x", 1), ("y", 1j)):
            fixed[f"{name}{i}{j}"] = (fixed[str(i)] + phase * fixed[str(j)]) / np.sqrt(
                2
            )
    return fixed


def calibrate(rng, unitary):
    counts = {
        name: sample(rng, abs(unitary @ ray) ** 2, CAL_SHOTS).tolist()
        for name, ray in pilots().items()
    }
    work = np.asarray(headline.reconstruct(counts), dtype=complex)
    values, basis = np.linalg.eigh(work)
    return {"counts": counts, "readings": values.tolist()}, basis


def pair_in_system(matrix, position):
    return np.kron(matrix, np.eye(3)) if position == 0 else np.kron(np.eye(3), matrix)


def pair_marginal(state, position):
    tensor = state.reshape((3,) * 6)
    axes = (2, 5) if position == 0 else (0, 3)
    return np.trace(tensor, axis1=axes[0], axis2=axes[1]).reshape(9, 9)


def stopped_branches(first, last, turns):
    cold = previous.outer(COLD)
    initial = np.kron(np.kron(first, cold), last)
    outside = [pair_in_system(np.kron(rot, rot), i) for i, rot in enumerate(turns)]
    cuts = [
        [pair_in_system(projector, i) for projector in previous.PROJECTIONS]
        for i in range(2)
    ]
    first_stop, second_stop = {}, {}
    for a in range(8):
        cut = cuts[0][a & 1]
        before = capacity.prior_signs(first, cold, a) * (cut @ initial @ cut)
        weight = np.trace(before).real
        if weight < 1e-14:
            continue
        first_stop[(a,)] = pair_marginal(before, 0)
        end = outside[0] @ before @ outside[0].conj().T if is_active(a) else before
        store = np.einsum("abcadc->bd", end.reshape((3,) * 6)) / weight
        for b in range(8):
            cut = cuts[1][b & 1]
            before = capacity.prior_signs(last, store, b) * (cut @ end @ cut)
            if np.trace(before).real > 1e-14:
                second_stop[a, b] = pair_marginal(before, 1)
    return first_stop, second_stop


def read_stop(rng, branches, basis, stop):
    pair_basis = np.kron(basis, basis)
    table = np.zeros((8,) * stop + (10,))
    for codes, sub in branches.items():
        if is_active(codes[-1]):
            table[codes][:9] = np.diag(pair_basis.conj().T @ sub @ pair_basis).real
        else:
            table[codes][9] = np.trace(sub).real
    flat = sample(rng, table, WORK_SHOTS)
    return [[int(i), int(flat[i])] for i in np.flatnonzero(flat)]


def recoil_arm(rng, unitary, ray, width):
    target = unitary @ ray
    if width == 0:
        material = sample(rng, abs(target) ** 2, CHECK_SHOTS).tolist()
        yes = [CHECK_SHOTS, 0]
        return {"material": material, "target_yes_no": yes}

    # On each populated shell q=n+b all n=0,1,2 exist. Applying the
    # target matrix there is unitary. Identity on other shells completes it.
    total_rungs = width + 4
    pointer = np.zeros((3, total_rungs), dtype=complex)
    for n in range(3):
        for m in range(3):
            start = 2 + n - m
            pointer[m, start : start + width] += unitary[m, n] * ray[n] / np.sqrt(width)
    joint = sample(rng, abs(pointer) ** 2, CHECK_SHOTS).reshape(3, total_rungs)
    overlap = float(np.linalg.norm(target.conj() @ pointer) ** 2)
    yes = sample(rng, [overlap, 1 - overlap], CHECK_SHOTS)
    return {"material_store": joint.tolist(), "target_yes_no": yes.tolist()}


def port_data(rng, excerpt, optical, port):
    weak_word, raw, original, _, _ = source(excerpt, port, optical["contrast"])
    frame = original[:, [2, 0, 1]]
    raw_ray = frame.conj().T @ raw
    path = previous.path_for(port)
    centre = path[1]
    sector = rest.sphere.first_word(excerpt)[port]
    turns, bases, edges = {}, {}, {}
    for address in (path[0], path[2]):
        u = previous.turn((address, centre), sector, True)
        if np.linalg.norm(u.imag) > 1e-10:
            raise ArithmeticError(
                "The zero-quadrupole candidate must act by a real rotation"
            )
        turns[address] = frame.conj().T @ u @ frame
        cal, bases[address] = calibrate(rng, turns[address])
        recoil = {}
        for name, ray in (("cold", COLD), ("upper", UPPER), ("return", raw_ray)):
            recoil[name] = {
                str(m): recoil_arm(rng, turns[address], ray, m) for m in (0, 1, 65)
            }
        edges[str(address)] = {"active_calibration": cal, "recoil": recoil}
    stocks = {str(i): previous.outer(ray) for i, ray in enumerate((COLD, AXIAL, UPPER))}
    stocks["L"] = previous.outer(raw_ray)
    inputs = {
        "return": stocks["L"],
        "cartesian": previous.outer(frame.conj().T @ np.eye(3)[1]),
        "tracial": np.eye(3) / 3,
        "cold": stocks["0"],
        "upper": stocks["2"],
    }
    preparation = {
        name: sample(rng, np.diag(rho).real, CHECK_SHOTS).tolist()
        for name, rho in inputs.items()
    }
    clock = {}
    propagated = frame.conj().T @ np.linalg.matrix_power(weak_word, 64) @ frame
    for name in ("return", "tracial"):
        clock[name] = {}
        for stop, run in (("0", np.eye(3)), ("64", propagated)):
            rho = run @ inputs[name] @ run.conj().T
            clock[name][stop] = {}
            for label, phase in (("x", 1), ("y", 1j)):
                plus, minus = (
                    (COLD + phase * AXIAL) / np.sqrt(2),
                    (COLD - phase * AXIAL) / np.sqrt(2),
                )
                analyzer = np.column_stack((plus, minus, UPPER))
                probabilities = np.diag(analyzer.conj().T @ rho @ analyzer).real
                clock[name][stop][label] = sample(
                    rng, probabilities, CHECK_SHOTS
                ).tolist()
    orders = {}
    for name, route in (("forward", path), ("reverse", path[::-1])):
        work_banks = {}
        visits = (route[0], route[2])
        for load in capacity.LABELS:
            order = load if name == "forward" else load[::-1]
            branches = stopped_branches(
                stocks[order[0]], stocks[order[1]], [turns[p] for p in visits]
            )
            work_banks[load] = [
                read_stop(rng, branches[j], bases[p], j + 1)
                for j, p in enumerate(visits)
            ]
        orders[name] = work_banks
    return {
        "path": list(path),
        "sector": int(sector),
        "preparation": preparation,
        "clock": clock,
        "edges": edges,
        "orders": orders,
    }


def acquire():
    excerpt, optical, *_ = loaded_source()
    stations = []
    for seed in SEEDS:
        rng = np.random.default_rng(seed)
        stations.append(
            {str(p): port_data(rng, excerpt, optical, p) for p in mass.PORTS}
        )
    archived = previous.HERE / "capacity-counts.json.gz"
    raw = gzip.decompress(archived.read_bytes())
    meta = json.loads((previous.HERE / "capacity.json").read_bytes())
    if sha256(raw).hexdigest() != meta["counts_sha256_uncompressed"]:
        raise ValueError("prior three-dial archive differs from its receipt")
    records = {
        "seeds": list(SEEDS),
        "shots": {"calibration": CAL_SHOTS, "work": WORK_SHOTS, "check": CHECK_SHOTS},
        "source_sha256": optical["cell_excerpt_sha256"],
        "stations": stations,
        "prior_raw_sha256": sha256(raw).hexdigest(),
        "prior_shots": meta["shots"],
        "prior_seeds": meta["seeds"],
        "prior": json.loads(raw)["labs"],
    }
    return records


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    records = acquire()
    raw = encoded(records)
    summary = headline.analyse(json.loads(raw))
    summary["counts_sha256"] = sha256(raw).hexdigest()
    result = (json.dumps(summary, indent=2, allow_nan=False) + "\n").encode()
    counts, report = HERE / "records.json.gz", HERE / "results.json"
    if args.write:
        counts.write_bytes(gzip.compress(raw, mtime=0))
        report.write_bytes(result)
    elif gzip.decompress(counts.read_bytes()) != raw or report.read_bytes() != result:
        raise ValueError("The stopped material or work-store records changed")
    print(headline.display(summary))


if __name__ == "__main__":
    main()
