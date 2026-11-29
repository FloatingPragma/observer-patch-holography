"""Two actual native contacts and one shared terminal receiver on the four raw stocks."""
import argparse
import gzip
import hashlib
import json
import math
from functools import cache
from pathlib import Path

import numpy as np

from model.candidate_laws.mamenas_visser import candidate as law
from model.candidate_laws.mamenas_visser.openwave.row_03.weighed_return.instrument import loaded_source, mass, rest, source
from model.candidate_laws.mamenas_visser.openwave.row_04.independent_release.flight import is_active

HERE = Path(__file__).resolve().parent
SHOTS = 2**22
SEEDS = (725201, 725202)
ARMS = ("native", "fresh_delivery", "parked_turn")
LOADS = ("00", "10", "01", "11")
SWAP = np.eye(9).reshape(3, 3, 9).swapaxes(0, 1).reshape(9, 9)
PROJECTIONS = [(np.eye(9) + sign * SWAP) / 2 for sign in (-1, 1)]
RADIUS = 2 * math.sqrt(math.log(2 * (4 * 2 * 3 * 4 * 2 + 4 * 2 * 3) / .01) / (2 * SHOTS))


def outer(v):
    return np.outer(v, v.conj())


def path_for(port):
    adjacency = {p: set() for p in range(12)}
    for a, b in law.LABELLING:
        adjacency[a].add(b)
        adjacency[b].add(a)
    receiver = min(adjacency[port])
    other = min(adjacency[receiver] - {port} - adjacency[port])
    return port, receiver, other


@cache
def turn(edge, sector, active):
    lo = 3 * sector
    return law.seam_kraus(edge, math.sqrt(2) if active else 0.)[sector][lo:lo+3, lo:lo+3]


def contacts(donor, store, edge, sector, arm):
    """Unnormalized delivered-store marginals in the public AA,BB,AB code order."""
    joint = np.kron(donor, store)
    clone_plus = [(1 + np.trace(rho @ rho).real) / 2 for rho in (donor, store)]
    outputs = []
    for word in range(8):
        aa, bb, ab = [bool((word >> j) & 1) for j in (2, 1, 0)]
        clone_weight = np.prod([prob if bit else 1 - prob
                                for bit, prob in zip((aa, bb), clone_plus, strict=True)])
        cross = PROJECTIONS[int(ab)]
        post = cross @ joint @ cross
        keep = np.trace(post).real
        endpoint = (keep * store if arm == "fresh_delivery"
                    else np.trace(post.reshape(3, 3, 3, 3), axis1=0, axis2=2))
        spin = turn(edge, sector, is_active(word) and arm != "parked_turn")
        outputs.append(clone_weight * spin @ endpoint @ spin.conj().T)
    return outputs


def joint_table(donors, cold, frame, path, sector, arm):
    probabilities = np.zeros((8, 8, 3))
    for c, sub in enumerate(contacts(donors[0], cold, path[:2], sector, arm)):
        weight = sub.trace().real
        if weight < -1e-12:
            raise ArithmeticError("negative branch")
        if weight <= 1e-14:
            continue
        for d, end in enumerate(contacts(donors[1], sub / weight, (path[2], path[1]), sector, arm)):
            probabilities[c, d] = weight * np.diag(frame.conj().T @ end @ frame).real
    if probabilities.min() < -1e-12 or abs(probabilities.sum()-1) > 2e-12:
        raise ArithmeticError("incomplete common-meter distribution")
    probabilities = np.maximum(probabilities.round(13), 0.)
    return probabilities / probabilities.sum()


def encode(data):
    return (json.dumps(data, sort_keys=True, separators=(",", ":"), allow_nan=False) + "\n").encode()


def run():
    excerpt, optical, _, _ = loaded_source()
    time_record = json.loads((HERE.parents[1]/"row_03/weighed_return/passive_reference/time-balance.json").read_bytes())
    labs, raw_labs = [], []
    for index, seed in enumerate(SEEDS):
        rng = np.random.default_rng(seed)
        readings, raw_readings = {}, {}
        for port in mass.PORTS:
            _, vector, frame, _, _ = source(excerpt, port, optical["contrast"])
            # Final dial order is cold, axial, upper, independent of which donors were inserted.
            frame = frame[:, [2, 0, 1]]
            cold, live = outer(frame[:, 0]), outer(vector)
            sector = int(rest.sphere.first_word(excerpt)[port])
            reference = time_record["labs"][index]["optically_calibrated_standards"][str(port)]
            calibration = [rng.multinomial(SHOTS, np.eye(3)[j]).tolist() for j in range(3)]
            ports = path_for(port)
            item = {"path": list(ports), "sector": sector, "optical_interval": reference,
                    "known_three_level_calibration": calibration, "orders": {}}
            raw_port = {}
            for direction, path in (("forward", ports), ("reverse", ports[::-1])):
                order, traces = {}, {}
                for arm in ARMS:
                    entries, histories = {}, {}
                    for load in LOADS:
                        # Load bits follow the physical ports, also on a reversed read.
                        sequence = load if direction == "forward" else load[::-1]
                        donors = [live if bit == "1" else cold for bit in sequence]
                        table = joint_table(donors, cold, frame, path, sector, arm)
                        draw = rng.multinomial(SHOTS, table.ravel()).reshape(table.shape)
                        counts = draw.sum(axis=(0, 1))
                        entries[load] = {"counts": counts.tolist(), "level_law": table.sum(axis=(0, 1)).round(12).tolist(),
                                         "measured_rungs": float(counts @ np.arange(3) / SHOTS)}
                        histories[load] = draw.tolist()
                    coeff = {"00": 1, "10": -1, "01": -1, "11": 1}
                    delta = sum(c * entries[k]["measured_rungs"] for k, c in coeff.items())
                    exact = sum(c * np.dot(entries[k]["level_law"], np.arange(3)) for k, c in coeff.items())
                    order[arm] = {"loads": entries, "connected_rungs": float(delta),
                                  "connected_law": round(float(exact), 12)}
                    traces[arm] = histories
                item["orders"][direction], raw_port[direction] = order, traces
            readings[str(port)], raw_readings[str(port)] = item, raw_port
        labs.append(readings)
        raw_labs.append(raw_readings)
    raw = encode({"seeds": SEEDS, "source_ports": list(mass.PORTS),
                  "wires": "public first and second codes 4 AA+2 BB+AB, final cold/axial/upper",
                  "labs": raw_labs})
    summary = {"schema": "mv.shared.two_stock.receiver.v1", "source_sha256": optical["cell_excerpt_sha256"],
               "shots": SHOTS, "seeds": SEEDS, "single_mean_99_family_radius": RADIUS,
               "connected_99_family_radius": 4*RADIUS, "counts_uncompressed_sha256": hashlib.sha256(raw).hexdigest(),
               "labs": labs}
    return summary, raw


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    data, raw = run()
    text = json.dumps(data, indent=1, allow_nan=False) + "\n"
    target, banks = HERE/"results.json", HERE/"counts.json.gz"
    if args.write:
        target.write_text(text)
        banks.write_bytes(gzip.compress(raw, mtime=0))
    elif text != target.read_text() or raw != gzip.decompress(banks.read_bytes()):
        raise SystemExit("Shared receiver replay differs.")
    print("Verified both laboratories' complete two-contact histories and common receiver.")

