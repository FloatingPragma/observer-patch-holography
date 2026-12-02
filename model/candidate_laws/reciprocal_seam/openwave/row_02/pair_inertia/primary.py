"""Pair-state comparisons on the actual external mouths of the six collider rings."""

import argparse
from collections import Counter
from functools import lru_cache
import gzip
from hashlib import sha256
import json
import math
from pathlib import Path

import numpy as np
import sympy as sp

from model.experiments.joined_seam.replay import LOADS, WEAK_DOWN, WEAK_UP, charged_write
from ...receipts import matches
from tools.strict_json import load, loads
from .spectrum import lowest_pair_state, pair_basis

HERE = Path(__file__).resolve().parent
RECEIPT = HERE / "primary.json"
SOURCE_HASH = "593236dbbd1bc36b306f8b1f8c6c3168f9a9401835f5a641135eb443d09f11f4"
PINS = {
    "exchange-rings.json": "2e38b1ff708afd04f7e8e96504bcf3a132dad77c4d1122f626b57c0c72f745b0",
    "guide-rings.json": "6bfb18223c2e0fc414246ea7e13470a0312b595ebe10cb1bd256a6291c034e9d",
    "material-ports.json": "8b5d5f4de59faa63cf13df56eb504d4cfe29d5d4247fe4679a9bc9e7a65aaaca",
    "probe-fixtures.json": "e04696a58d9e4d76e4cfad4e08be1ae159ead098a23c5f73a903ebd66ed0e2d7",
    "native-wiring/manifest.json": "71f7a2678b1e0e7a4676ade9e3e733b526c781f83a830f26e84a1467de9d466e",
}
I4 = np.eye(4)
SWAP = I4[[0, 2, 1, 3]]
ODD = (I4 - SWAP)/2
RIGHT = np.diag([0, 1, 0, 1])


def require(ok, message):
    if not ok:
        raise ValueError(message)


def centroid(depth, station):
    """Invert the collider's native stationAt child maps, from the last digit to the first."""
    a = b = c = 1
    half = 3
    for level in range(depth):
        digit = (station >> (2*level)) & 3
        a, b, c = ((a+half, b, c), (c, a+half, b), (b, c, a+half),
                   (half-b, half-c, half-a))[digit]
        half *= 2
    require(station >> (2*depth) == 0 and min(a, b, c) > 0, "Outside native station chart")
    return a, b


def native_neighbor(x, y, directions, slot):
    """Decode the native tile's directed gateway at this triangular cell."""
    direction = (directions >> (2*slot)) & 3
    if direction == 3:
        return None  # The release lacks a corroborating in-chart neighbor.
    sign = 1 if x % 3 == 1 else -1
    dx, dy = ((1, 1), (-2, 1), (1, -2))[direction]
    return x + sign*dx, y + sign*dy


def acquire(checkout):
    directory = checkout / "docs/LSS/data"
    files = {}
    for name, digest in PINS.items():
        raw = (directory/name).read_bytes().replace(b"\r\n", b"\n")
        require(sha256(raw).hexdigest() == digest, f"Source changed: {name}")
        files[name] = loads(raw.decode("utf-8"))
    chart = files["material-ports.json"]
    manifest = files["native-wiring/manifest.json"]
    fixtures = {f["id"]: f for f in files["probe-fixtures.json"]["cases"]}
    guides = {f["id"]: f for f in files["guide-rings.json"]}
    side, width = manifest["cells_per_side"], manifest["tile_width"]
    cells = 2*side**2

    @lru_cache(maxsize=32)
    def tile(board, x, y):
        spec = manifest["boards"][board]["tiles"][f"{x},{y}"]
        packed = (directory/"native-wiring"/board/spec[0]).read_bytes()
        raw = gzip.decompress(packed)
        require(sha256(packed).hexdigest() == spec[3] and sha256(raw).hexdigest() == spec[4]
                and len(raw) == cells*9, "Native tile differs")
        return raw

    def mouth(board, s, peer):
        owner, slot = s["station"], s["slot"]
        spec = chart["boards"][board]
        frame = spec["root_frame"]
        for k in reversed(range(spec["chart_depth"])):
            frame = chart["child_frames"][frame][(owner >> (2*k)) & 3]
        require(chart["material_ports_by_slot"][frame][slot] == s["port"], "Wrong material mouth")
        depth = manifest["boards"][board]["depth"]
        x, y = centroid(depth, owner)
        tx, lx = divmod(x, width)
        ty, ly = divmod(y, width)
        index = 2*((ly//3)*side+lx//3) + lx%3-1
        raw = tile(board, tx, ty)
        require(lx%3 in (1, 2) and lx%3 == ly%3 and raw[index] & 128, "Missing native cell")
        require(native_neighbor(x, y, raw[2*cells+index], slot) == centroid(depth, peer["station"]),
                "Native gateway points away from the registered peer")
        return [owner, slot, s["port"], int(bool(raw[index] & (1 << slot))),
                raw[(3+slot)*cells+index], raw[(6+slot)*cells+index]]

    sources = []
    for ring in files["exchange-rings.json"]["rings"]:
        board, ident, sites = ring["board"], ring["id"], ring["sites"]
        guide, fixture = guides[ident], fixtures[ident]
        require(board == guide["board"] == fixture["board"]
                and ring["survey_sha256"] == guide["archive_shard_sha256"] == fixture["shard_sha256"]
                and len(sites) == 18, "Mixed collider registrations")
        contacts = []
        for i in range(6):
            left, right = sites[3*i+2], sites[(3*i+3)%18]
            ix, jx = guide["ring_indices"][i], guide["ring_indices"][(i+1)%6]
            canon = [ix, left["slot"], jx, right["slot"]]
            require([fixture["nodes"][ix], fixture["nodes"][jx]] == [left["station"], right["station"]]
                    and [left["slot"], right["slot"]] == guide["facing_slots"][i]
                    and (canon in fixture["ports"] or canon[2:]+canon[:2] in fixture["ports"]),
                    "Uncorroborated gateway")
            contacts.append([mouth(board, left, right), mouth(board, right, left)])
        birth = fixture["formation"]
        require([v[0] for v in contacts[0]] == [birth["source_offset"], birth["partner_offset"]]
                and contacts[0][0][4] == birth["formation_rank"]
                and {v[5] for v in contacts[0]} == {18, 24}, "Tagged seam lacks its native repair")
        sources.append({"board": board, "fixture": ident, "contacts": contacts})
    return sources


def ordinary():
    """Derive the local weak operation after writing, applying the guard and unwriting."""
    inputs = [(x, y) for x in range(len(LOADS)) for y in range(len(LOADS))]
    columns = [charged_write(x, y) for x, y in inputs]
    labels = sorted({q for column in columns for q in column if abs(q[1]) < 2})
    w = sp.Matrix([[col.get(q, 0) for col in columns] for q in labels])
    weak = [inputs.index((x, y)) for x in (WEAK_UP, WEAK_DOWN) for y in (WEAK_UP, WEAK_DOWN)]
    returned = w.H * w[:, weak]
    require(returned == sp.eye(len(inputs))[:, weak], "Quiet operation changes or leaks the staged code")
    return np.array(returned[weak, :], dtype=complex)


def reduced(ket, left):
    """Two active operands; spectators with the same outside bit string interfere."""
    right = (left+1)%18
    columns = {}
    for pair, amplitude in zip(pair_basis(18), ket, strict=True):
        outside = tuple(x for x in pair if x not in (left, right))
        column = columns.setdefault(outside, np.zeros(4, dtype=complex))
        column[2*int(left in pair)+int(right in pair)] += amplitude
    joint = np.stack(list(columns.values()), axis=1)
    return joint @ joint.conj().T


def response(rho, gate):
    out = gate @ rho @ gate.conj().T
    # Tr(rho U) is the joint return amplitude of any purification of rho.
    overlap = np.trace(rho @ gate)
    # Deliberately copying both weak signs dephases the input across the four words.
    copied = sum(abs(np.diag(rho @ gate))**2)
    # A fresh stock with the correct driven marginal has no correlations
    # with the retained reference. The driven target then projects with sum(lambda^3).
    swapped = np.trace(rho @ SWAP @ gate)
    return {"right_down_change": float(np.trace(RIGHT @ (out-rho)).real),
            "two_port_trace_distance": float(np.abs(np.linalg.eigvalsh(out-rho)).sum()/2),
            "joint_return": float(abs(overlap)**2), "joint_return_after_weak_sign_copy": float(copied),
            "both_stocks_exchanged_target": float(abs(swapped)**2),
            "driven_target_with_independent_stock": float(np.trace(rho @ rho @ rho).real)}


def rounded(metrics):
    return {k: round(v, 10) + 0. for k, v in metrics.items()}


def read(sources):
    source_bytes = json.dumps(sources, sort_keys=True, separators=(",", ":")).encode()
    require(sha256(source_bytes).hexdigest() == SOURCE_HASH, "Changed addressed source records")
    native = ordinary()
    _, alternating = lowest_pair_state(18, 9)
    _, neighbor = lowest_pair_state(18, 8)
    packet = (alternating+neighbor)/math.sqrt(2)
    gates = {name: I4+(phase-1)*ODD for name, phase in (("quarter", -1j), ("full", -1))}
    gates["ordinary"] = native
    actual = Counter()
    per_edge = []
    for j in range(6):
        entry = {}
        for name, state in (("alternating", alternating), ("packet", packet),
                            ("reversed_packet", packet.conj())):
            rho = reduced(state, 3*j+2)
            require(np.allclose(np.trace(rho), 1) and np.min(np.linalg.eigvalsh(rho)) >= -1e-12,
                    "Invalid local pair preparation")
            entry[name] = {k: rounded(response(rho, u)) for k, u in gates.items()}
        per_edge.append(entry)
    require(len(sources) == 6 and len({s["fixture"] for s in sources}) == 6, "Missing collider fixtures")
    decisions = []
    for item in sources:
        require(len(item["contacts"]) == 6, "Incomplete mouth schedule")
        rows = []
        for j, (left, right) in enumerate(item["contacts"]):
            enrolled = bool(left[3] and right[3])
            rank, a, b = left[4], left[5], right[5]
            require(rank == right[4] and (0 < rank < 255) == enrolled and a >> 4 == b >> 4
                    and (a >> 4 == 3) == (not enrolled)
                    and ((a & 3), (a >> 2) & 3) == (((b >> 2) & 3), b & 3),
                    "Invalid archived reciprocal service")
            require(a >> 4 in (0, 1, 3) and (a >> 4 == 1) ==
                    (enrolled and abs((a & 3) - ((a >> 2) & 3)) == 2), "Incorrect archived decision")
            actual[str(a >> 4)] += 1
            rows.append({"edge": j, "registered_equal_load_word_on_each_side": 5 if enrolled else 53,
                         "exchange_if_enrolled": "quarter" if enrolled else "ordinary"})
        decisions.append({"fixture": item["fixture"], "contacts": rows})
    # In the alternating state the two one-down words have distinct outside
    # partner positions, which a held reference can read without touching the ports.
    alternating_rho = reduced(alternating, 2)
    which_side = {name: round(float((alternating_rho[1, 1]*abs(u[2, 1])**2 +
                                     alternating_rho[2, 2]*abs(u[1, 2])**2).real), 12)
                  for name, u in gates.items()}
    return {"archived_status_counts": dict(sorted(actual.items())), "local_comparisons_by_edge": per_edge,
            "alternating_reference_marks_down_at_opposite_mouth": which_side,
            "matched_service_or_refusal": decisions}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--collider", type=Path)
    parser.add_argument("--verify", action="store_true")
    args = parser.parse_args()
    source = acquire(args.collider) if args.collider else load(RECEIPT)["sources"]
    result = {"source_sha256": PINS, "sources": source, "readings": read(source)}
    if args.verify:
        require(matches(RECEIPT, result), "Different primary pair receipt")
    else:
        print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
